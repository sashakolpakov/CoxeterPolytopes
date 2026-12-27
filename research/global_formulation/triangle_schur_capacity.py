"""Two common-wall PSD tests for an ideal triangle corner.

The varying affine diagram T at that cusp contains the marks a,b; its
other nodes support the triangle. The opposite sidewall x has strictly
negative pairing with this cusp ray. The positive affine kernel implies
that x contacts some node j of T. Both (T-a)+x and (T-b)+x are PSD
principal sets at the other two actual corners, also at nonsimple cusps.
In roots of square two every nonzero contact has magnitude at least one.
For a deleted spherical Gram B, inverse positivity and p^T B^-1 p <= 2
force (B^-1)_jj <= 2 on each contacted node present in the deletion.
The same j must pass both tests wherever present.

Each pair in a rank-r factor occurs at V/(r+1) corners in its product
link. Summing the true affine weight w, or 1-w, over eligible pairs
bounds paid and unpaid ideal triangle mass. The argument covers every
rank; all ranks through 56 are instantiated for this dimension-57 LP.
See the triangle exclusions lemma in the retained article.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from . import conic, data, supporting_counts

SOURCES = ("research/global_formulation/supporting_counts.py",
           "research/global_formulation/cusp_rank_lift.py", data.LITERAL,
           "manuscripts/finite_volume57_consolidated.tex")


def contacts(kind, rank):
    graph = supporting_counts.labelled_graph(kind, rank, affine=True)
    squared = {3:1, 4:2, 6:3}
    # The parallel A1 bond disappears after either deletion.
    masks = []
    for deleted in range(rank+1):
        @cache
        def pivot(node, parent):
            return 2-sum((F(squared[label], 1)/pivot(k,node)
                          for k,label in graph[node].items() if k!=parent and k!=deleted), F(0))
        mask = 1 << deleted
        for j in range(rank+1):
            if j != deleted:
                diagonal = pivot(j,-1)
                if diagonal <= 0:
                    raise ValueError("Nonpositive spherical deletion pivot")
                if 2*diagonal >= 1:
                    mask |= 1 << j
        masks.append(mask)
        pivot.cache_clear()
    return masks


@cache
def coefficients():
    literal = data.literal_module()
    types = list(data.affine_types()) + [(k,r) for k in ("A","B","C","D")
                                         for r in range(data.AFFINE_MINIMUM,57)]
    result = {}
    for kind,r in types:
        masks = contacts(kind,r)
        paid, unpaid = F(0), F(0)
        for i,j in combinations(range(r+1),2):
            if masks[i] & masks[j]:
                w = literal.affine_weight(kind,r+1,i,j)
                if not 0 <= w <= 1:
                    raise ValueError("Invalid affine feature")
                paid += w
                unpaid += 1-w
        result[kind,r] = (paid,unpaid)
    return result


def local_checks():
    checks = 0
    for r in range(2,57):
        m = r+1
        masks = contacts("A",r)
        for i in range(m):
            for j in range(m):
                k=(j-i) % m
                assert bool(masks[i] & (1 << j)) == (k*(m-k) <= 2*m)
                checks += 1
    for kind,r,i,j in (("A",9,0,5),("A",10,0,5),("D",9,6,8)):
        masks = contacts(kind,r)
        assert masks[i] & masks[j] == 0, (kind,r,i,j)
    bank=coefficients()
    assert all(bank["A",r][1] == 0 for r in range(1,57))
    assert all(0 <= paid+unpaid <= r*(r+1)//2 for (_,r),(paid,unpaid) in bank.items())
    return dict(cycle_inverse_entries_checked=checks, published_exclusions_checked=3,
                affine_types_checked=len(bank), rank_one_paid=bank["A",1][0])


def extend(parent):
    meta=parent["metadata"]
    assert meta["threshold"] == meta["upper_dimension"] == 57
    ideal="projected_ideal_vertices"
    slots={tuple(m):s for m,s in meta["moment_coordinates"][ideal]}
    scale=F(meta["measure_mass_scales"][ideal])/57
    bank=coefficients()
    paid, unpaid = {}, {}
    for (kind,rank),(p,u) in bank.items():
        key=slots[(f"u_{kind}{rank}",)] if rank<data.AFFINE_MINIMUM else f"cusp_rank_{kind}{rank}"
        assert key in parent["variables"]
        if p: paid[key] = scale*p/(rank+1)
        if u: unpaid[key] = scale*u/(rank+1)
    paid["triangle_atom2"]=-1
    unpaid.update(triangle_ideal_corner=-1,triangle_atom2=1)
    rows=[dict(name=label, entries=[[conic.times(1/max(map(abs,q.values())),q)]])
          for label,q in (("triangle_shared_affine_paid_capacity",paid),
                          ("triangle_shared_affine_unpaid_capacity",unpaid))]
    return conic.model(parent["variables"],[*parent["blocks"],*rows],parent["equations"],meta), {
        "rule":"two PSD deletion tests with a common contacted node",
        "paid_and_unpaid_pair_sums":{f"{k}{r}":list(pair) for (k,r),pair in bank.items()}}
