"""Orient actual slices of vertex links using the common global height.

In a mixed simple link Q of dimension R, truncate above the height of the
original chamber vertex, obtaining a simple lower polytope Q' with new facet
S (dimension R-1). With a small generic perturbation the old lower vertices
keep their original indices. Every vertex in S has one descending edge off
S and the index from the perturbed height on S. Thus h_j(Q')=b_j+h_(j-1)(S)
where b_j counts lower vertices of index j. Symmetry for Q' and S gives
b_j-b_(R-j)=g_j(S). For an uncut link the differences vanish. For the
selected-index histogram its antisymmetric part D_j=(p_j-p_(R-j))/2 is
the sum of these slice g_j divided by f2.

For a simplex link with d lower vertices, the order has indices 0,...,R
in increasing height. Its D_j is one for j<min(d,n-d) and zero otherwise.
This applies at every finite vertex and every single-factor ideal vertex.
Their common occupations at each depth are used for every j. Only the two
extrema of the original chamber can have depth zero; their combined mass
is 2/f2=p_R, by the top face identity.

For the remaining links the g-theorem on the simplicial polar of S gives a
nonnegative O-sequence. A t-factor link has R+t facets, so its section has
at most R+t facets and g_1(S)<=t. In a multicomplex on at most t variables,
(j+1)g_(j+1)<=(j+t)g_j: deleting one variable with multiplicity from
a degree j+1 monomial counts j+1 arrows; the possible arrows into a
degree j monomial x^a have total multiplicity at most sum(a_i+1).
Also g_j=b_j-b_(R-j)<=h_j(Q). For any distinguished factor s the atom
h_j(Q)/V is at most 1/(s+1) by convolution and at most the cumulative
upper tail from height_face_vector. Multiplying by 1-s/R and summing over
factors bounds (t-1)g_j. The parent factor measure times scale/n gives
V/f2 per factor occurrence. For general convex polytopes see P. McMullen,
On simple polytopes, Invent. Math. 113 (1993), 419-444.
"""
from fractions import Fraction as F
from . import conic, cusp_height_support as support, height_face_vector as face
from .moments import Program

N, R = face.N, face.R
BANK = "link_slice_depths"
SOURCES = tuple(sorted(set((*face.SOURCES,"research/global_formulation/height_face_vector.py",
                            "research/global_formulation/link_slice_orientation.py"))))


def extend(parent):
    meta = parent["metadata"]
    if BANK in meta["moment_coordinates"] or face.BANK not in meta["moment_coordinates"]:
        raise ValueError("Expected the selected-index histogram without depth occupations")
    factors,_,_,scale = support._factor_slots(parent)
    finite = {tuple(m):v for m,v in meta["moment_coordinates"][face.FINITE]}
    simple = {finite[()]:F(meta["measure_mass_scales"][face.FINITE])/N**4}
    # The raw count times scale/N gives V/f2. On a simplex cusp V=N.
    for factor in factors:
        if factor["rank"]==R:
            simple[factor["variable"]] = scale/N**2
    depths = [f"simple_link_depth_{d}" for d in range(N//2+1)]
    indices = [f"selected_height_index_{j}" for j in range(R+1)]
    p = Program()
    for name in depths:
        p.ge(name+"_nonnegative",{name:F(1)})
    p.eq("simple_link_depth_mass",conic.plus(simple,{v:F(-1) for v in depths}))
    p.ge("simple_extrema_from_global_extrema",{indices[R]:F(1),depths[0]:F(-1)})
    def other(j):
        return conic.plus({indices[j]:F(1,2),indices[R-j]:F(-1,2)},
                          {d:F(-1) for d in depths[j+1:]})
    for j in range(R//2):
        g = other(j)
        p.ge(f"nonsimple_slice_g_{j}",g)
        shell = {indices[j]:F(1,2),indices[R-j]:F(1,2)}
        p.ge(f"nonsimple_slice_g_upper_{j}",conic.plus(shell,conic.times(-1,simple),conic.times(-1,g)))
        if j+1<R//2:
            bound = {}
            for factor in factors:
                s = factor["rank"]
                upper = min(F(1,s+1), face._tail_pair(s,j)[1])
                bound[factor["variable"]] = scale/N*(1-F(s,R))*upper
            p.ge(f"nonsimple_slice_monomial_growth_{j}",conic.plus(bound,
                     conic.times(j+1,g),conic.times(-j-1,other(j+1))))
    details = dict(dimension=N, simplex_depths=len(depths), new_inequalities=len(p.blocks),
                   common_normalization="per two-face",actual_polytope_lift=__doc__)
    updated = dict(meta,moment_coordinates={**meta["moment_coordinates"],BANK:[[[d],d] for d in depths]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales],
        **{BANK:details})
    return conic.model([*parent["variables"],*depths],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],updated),details


def local_checks():
    from itertools import product
    checks = 0
    for parts in ((8,),(3,4),(1,3,4),(2,2,2,1),(1,)*6,(4,5,6)):
        total = sum(parts)
        t = len(parts)
        vertices = list(product(*(range(r+1) for r in parts)))
        # Every prefix of these perturbed linear orders is a transverse cut.
        for coeff in (tuple(range(1,t+1)),tuple(2**i for i in range(t))):
            ordered = sorted(vertices,key=lambda v:(sum(c*x for c,x in zip(coeff,v)),v))
            h = [0]*(total+1)
            for v in ordered:
                h[sum(v)] += 1
            b = [0]*(total+1)
            for d in range(len(ordered)+1):
                g = [b[j]-b[total-j] for j in range((total-1)//2+1)]
                if min(g)<0 or any(g[j]>h[j] for j in range(len(g))):
                    raise ValueError("A genuine transverse section violates its g-bounds")
                if any((j+1)*g[j+1]>(j+t)*g[j] for j in range(len(g)-1)):
                    raise ValueError("A genuine section violates the monomial growth bound")
                if t==1 and g != [int(j<min(d,total+1-d)) for j in range(len(g))]:
                    raise ValueError("Incorrect simplex depth accounting")
                if d<len(ordered):
                    b[sum(ordered[d])] += 1
                checks += 1
    return dict(status="LINK_SLICE_ORIENTATION_CHECKED",product_height_sections=checks,
                section_dimension=R-1,simplex_depths=N//2+1)
