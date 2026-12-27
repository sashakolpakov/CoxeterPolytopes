"""Remove tetrahedral cofaces from the triangle budget for exceptional square flags.

In a maximal simplex on a finite--finite edge let m be the number of
finite vertices and s the number of ideal ones. The partition proved in
simplex_endpoint_core_flags assigns each compact or one-ideal triangle to
exactly one class. In particular a compact triangle's three finite edges
give the same maximal class. Inside the class simplex each such triangle
has m+s-3 distinct tetrahedral cofaces (choose one more vertex). These
are three-faces of the original chamber and none is an exceptional
triangular prism or quadrangular pyramid in the four-right-spokes argument.

Counting incidences (triangle, three-face), each discarded tetrahedron is
counted once for each of its relevant triangular faces. Those incidences
were separate units in the original triangle budget. The budget was
(n-2)(2T0+T1) in four times the original spoke inequality. Subtract
K=sum (m+s-3)(2T0_class+T1_class) before charging the exceptional flags.

Write e=choose(m,2), x=m-2, y=s. Then 3T0_class=e*x, T1_class=e*y,
and 3K_class=e*(x+y-1)*(2x+3y). Taking lower affine supports of this
integer table gives original-coordinate inequalities; an isolated finite
edge corresponds to (0,0) with K=0. The state domain is the complete
outer list of finite/ideal cardinalities from the actual core lift.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import conic, simplex_endpoint_core_flags as endpoints
from . import three_face_spoke_flags as spoke


BANK = "simplex_prism_incidence"
SOURCES = tuple(sorted({*endpoints.SOURCES,*spoke.SOURCES,
    "research/global_formulation/simplex_prism_incidence.py"}))


@cache
def _states():
    records,_ = endpoints._records()
    return tuple(sorted((m-2,s,(m+s-3)*(2*(m-2)+3*s)) for m,s in records))


@cache
def _supports():
    """All nonvertical lower facets, using exact integer sidedness tests."""
    states = _states()
    result = set()
    for p,q,r in combinations(states,3):
        x,y,z = p
        u,v,w = (a-b for a,b in zip(q,p,strict=True))
        i,j,k = (a-b for a,b in zip(r,p,strict=True))
        det = u*j-v*i
        if not det:
            continue
        bx,by = w*j-v*k,u*k-w*i
        const = z*det-bx*x-by*y
        if det<0:
            det,bx,by,const = -det,-bx,-by,-const
        if all(t*det>=const+bx*a+by*b for a,b,t in states):
            result.add((F(const,det),F(bx,det),F(by,det)))
    if not result:
        raise ValueError("Missing lower hull of simplex coface costs")
    # K>=0 also holds on any class, including isolated finite edges.
    return tuple(sorted(result|{(F(0),F(0),F(0))}))


def _ff_edges(parent):
    finite,_,scale,_ = endpoints.mixed._populations(parent)
    counts = {slot:scale*rank/(2*spoke.N**3) for (_,rank),slot in finite.items()}
    counts[endpoints.transport.MASS] = F(-1,2)
    return counts


def row(parent, spoke_prices, support):
    """Replay a selected tetrahedral deduction and its original spoke prices."""
    support = tuple(map(F,support))
    if support not in _supports():
        raise ValueError("Unverified lower support for tetrahedral coface costs")
    a,b,c = support
    cost = conic.plus(conic.times(a,_ff_edges(parent)),
                      {"triangles_with_0_ideals":3*b,"triangles_with_1_ideals":c})
    return conic.plus(spoke.row(parent,spoke_prices),conic.times(F(-1,12),cost))


def row_candidates(parent,point,spoke_rows=None):
    ff = conic.value(_ff_edges(parent),point)
    t0,t1 = (point[f"triangles_with_{j}_ideals"] for j in (0,1))
    value,support = max((a*ff+3*b*t0+c*t1,(a,b,c)) for a,b,c in _supports())
    if spoke_rows is None:
        spoke_rows = spoke.row_candidates(parent,point)
    out = []
    for name,_,record in spoke_rows:
        form = row(parent,record["prices"],support)
        slack = conic.value(form,point)
        if slack!=record["source_slack"]-value/12:
            raise ValueError("Tetrahedral coface deduction disagrees with its original coordinates")
        out.append((BANK+"_"+name,form,dict(spoke_prices=record["prices"],support=support,
                    tetrahedral_deduction_in_spoke_units=value/12,source_slack=slack)))
    return out


def local_checks():
    states,supports = _states(),_supports()
    for x,y,z in states:
        m,s = x+2,y
        edges = comb(m,2)
        if x*edges!=3*comb(m,3):
            raise ValueError("Simplex triangle multiplicity failed")
        nn = comb(m,3)*max(0,m+s-3)
        ni = edges*s*max(0,m+s-3)
        # Recount discarded incidences by class tetrahedra with four,
        # three, or two finite vertices, using the marked triangles.
        if nn!=4*comb(m,4)+comb(m,3)*s or ni!=3*comb(m,3)*s+2*edges*comb(s,2):
            raise ValueError("Prism/pyramid resource deduction double-counts a triangle coface")
        if z*edges!=3*(2*nn+ni):
            raise ValueError("Wrong scaling of tetrahedral coface subtraction")
        if max(a+b*x+c*y for a,b,c in supports)>z:
            raise ValueError("A supporting plane discards excess triangle cofaces")
    return dict(endpoint_cardinality_states=len(states),exact_lower_supports=len(supports),
                tetrahedral_recount_for_each_color_split=True,
                per_triangle_unique_even_with_three_finite_edges=True,
                common_deduction_for_both_spoke_prices=True)
