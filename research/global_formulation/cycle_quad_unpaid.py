"""One budget for unpaid long-cycle corners, with arbitrary spectators.

If both neighbors of ideal marks a,b on a cycle are ideal, the two other
sides x,y close the same deletion paths. On the supporting whites their
columns coincide respectively with a,b. In order m at mark distance d,
the square-two cycle Schur complement is a two-terminal Laplacian with
conductance lambda=1/d+1/(m-d), the two path conductances in parallel.
All four projected squares are lambda, with opposite products <=lambda-2.
Each adjacent Gram is PSD, so each adjacent absolute product is <=lambda.
The sums of the opposite pairs have squares <=4*lambda-4 and absolute
cross product <=4*lambda. For m>=10 and 3<=d<=m/2 we have lambda<=10/21.
The sums would span a negative plane inside the face Lorentz space (2,1).

At successive ideal vertices the rank and mark distance are preserved
when the missing cycle node is replaced. In a quadrilateral with >=3 ideal
vertices these form a connected path or a cycle. Any unpaid cycle corner
has distance >=3, so the middle of this path would contradict the Gram
test. Each quadrilateral carrying such corners has at least as many
finite as ideal corners. Triangles contribute no unpaid long-cycle mass.
Larger faces supply at most their total unpaid ideal mass.
"""
from fractions import Fraction as F
from . import conic, data, product_cycle_triangles as triangles, shared_mixed_edges

SOURCES = (*triangles.SOURCES, "research/global_formulation/product_cycle_triangles.py")


def extend(parent):
    _, ideal, _, scale = shared_mixed_edges._populations(parent)
    literal = data.literal_module()
    row = conic.form(quadrilaterals=4,quad_ideal_corner=-1,residual_ideal_corner=1,residual_atom2=-1)
    for r in triangles.RANKS:
        _, _, unpaid = triangles.cycle_payments(r,literal)
        row = conic.plus(row,conic.form(**{ideal["A",r]:-scale*unpaid/triangles.N}))
    block = dict(name="unpaid_long_cycles_need_finite_quad_corners",
                 entries=[[conic.times(1/max(map(abs,row.values())),row)]])
    child = conic.model(parent["variables"],[*parent["blocks"],block],parent["equations"],parent["metadata"])
    return child, dict(rank_range=[9,56], original_unit_row=row, new_coordinates=0)


def local_checks():
    literal = data.literal_module()
    count = 0
    for r in triangles.RANKS:
        m = r+1
        for d in range(1,m//2+1):
            if literal.affine_weight("A",m,0,d) < 1:
                lam = F(1,d)+F(1,m-d)
                assert d>=3 and lam<=F(10,21) and 4-4*lam>4*lam
                count += 1
    return dict(all_unpaid_mark_distances_checked=count, strict_signature_test=True)
