"""Count compact and noncompact cubical faces of dimensions 3..7 per two-face.

Each cubical face has 2d facets. Each noncompact cube has at least d
noncompact facets through a fixed ideal vertex. At a cusp, a simple d-face
gives a (d-1)-simplex in one factor of its link. A rank-r factor yields
V*binom(r,d-1)/d such flags, where V is the product of all factor vertex
counts. Finite vertices supply at most binom(n,d) flags each. All tesseracts
belong to the eight-facet bin. The companion modules prove the compact
ridge-growth inequalities and the upper dimension seven for both types.
"""
from fractions import Fraction as F
from math import comb
from . import conic, cubical_ridge_growth as growth, hypercube_direction_supply as supply
from . import three_face_cube_flags as cube

N = cube.N
MAX_D = supply.MAX_CUBE_DIMENSION
SOURCES = tuple(sorted({*growth.SOURCES,*supply.SOURCES,"research/global_formulation/cubical_face_counts.py",
                         "research/global_formulation/incidence.py"}))


def noncompact(d):
    return f"ideal_vertex_cube_f{d}"


def counts(d):
    if d > MAX_D:
        return {}, {}
    if d == 2:
        compact = cube._q()
        return compact, conic.plus({"quadrilaterals":F(1)},conic.times(-1,compact))
    return {growth.cube_name(d):F(1)}, {noncompact(d):F(1)}


def variables():
    return [v for d in range(3,MAX_D+1) for v in (growth.cube_name(d),noncompact(d))]


def demands_at(point):
    """Eliminate the two compact counts, preserving the signs of their prices."""
    c3 = max(F(0),conic.value(cube.cube_demand(point=point),point)/12)
    q = conic.value(cube._q(),point)
    candidates = [(max(F(0),(6*k-F(3*(N-3),2))*c3-comb(k+1,2)*q)/12,k)
                  for k in range(N-2) if 6*k >= F(3*(N-3),2)]
    c4,k = max(candidates)
    return dict(compact_three_lower=c3,compact_four_lower=c4,shared_cube_tangent=k,
                eight_facet_four_faces=point["count_h8"],tesseract_shortfall=c4-point["count_h8"])


def row_forms(parent,point):
    finite,ideal,sf,si = cube.mixed._populations(parent)
    finite_vertices = {slot:sf*r/N**4 for (_,r),slot in finite.items()}
    c3 = {growth.cube_name(3):F(12)}
    rows = {"cube_corner_demand":conic.plus(c3,conic.times(-1,cube.cube_demand()))}
    for k in range(N-1):
        rows[f"cube_edge_pair_{k}"] = conic.plus(c3,conic.times(-1,cube.cube_pair_demand(k)))
    for d in range(3,MAX_D+1):
        c,j = counts(d)
        all_cubes = conic.plus(c,j)
        smaller,smaller_ideal = counts(d-1)
        rows[f"compact_{d}_positive"] = c
        rows[f"noncompact_{d}_positive"] = j
        rows[f"all_{d}_face_budget"] = conic.plus(growth.face_count(N,d),conic.times(-1,all_cubes))
        rows[f"all_{d}_facets"] = conic.plus(conic.times(N-d+1,conic.plus(smaller,smaller_ideal)),
                                               conic.times(-2*d,all_cubes))
        rows[f"noncompact_{d}_facets"] = conic.plus(conic.times(N-d+1,smaller_ideal),conic.times(-d,j))
        finite_supply = conic.times(comb(N,d),finite_vertices)
        ideal_supply = {slot:si*F(comb(r,d-1),N*d) for (_,r),slot in ideal.items() if r>=d-1}
        rows[f"compact_{d}_vertex_flags"] = conic.plus(finite_supply,conic.times(-(2**d),c))
        rows[f"noncompact_{d}_ideal_flags"] = conic.plus(ideal_supply,conic.times(-1,j))
        rows[f"all_{d}_vertex_flags"] = conic.plus(finite_supply,ideal_supply,conic.times(-(2**d),all_cubes))
        for label,upper in supply.upper_forms(parent,d,point).items():
            rows[f"compact_{d}_{label}"] = conic.plus(upper,conic.times(-1,c))
        for label,row in growth.ridge_rows(N,d).items():
            if d == MAX_D:
                row = {v:a for v,a in row.items() if v!=growth.cube_name(d+1)}
            rows[f"compact_{d}_{label}"] = row
    c4,j4 = counts(4)
    rows["tesseract_bin"] = conic.plus({"count_h8":F(1)},conic.times(-1,conic.plus(c4,j4)))
    rows["cube_facets_by_four_face"] = conic.plus(
        {"count_h7":F(3),"count_h8":F(4),"count_h9":F(5),"count_K_large":F(1),"count_h_large":F(-4),
         growth.cube_name(3):F(-(N-3))},conic.times(4,c4))
    return rows


def local_checks():
    for d in range(3,8):
        for r in range(d-1,57):
            if F((r+1)*comb(r,d-1),d)!=comb(r+1,d):
                raise ValueError("Incorrect cusp flag normalization")
    return dict(ridge_growth=growth.local_checks(),ridge_supply=supply.local_checks(),
                simplex_link_cusp_flags=True,cube_dimensions=list(range(3,MAX_D+1)))
