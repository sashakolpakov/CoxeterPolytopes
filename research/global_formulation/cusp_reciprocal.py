"""For a <= r <= n-1, (n+a)-r-(a+1)*n/(r+1)=(r-a)*(n-1-r)/(r+1).
Summing over all long factors at each cusp and dividing by n² gives the row.
"""
from fractions import Fraction as F
from . import conic, data


def extend(parent):
    meta = parent["metadata"]
    n, a = meta["threshold"], data.AFFINE_MINIMUM
    assert n == meta["upper_dimension"] == 57
    measure = "projected_ideal_vertices"
    scale = F(meta["measure_mass_scales"][measure])
    slots = {tuple(m):s for m,s in meta["moment_coordinates"][measure]}
    row = {}
    for kind in ("A", "B", "C", "D"):
        for suffix, weight in (("count", F(n+a, n)), ("rank", F(-1, n)), ("reciprocal", -a-1)):
            row[slots[(f"tail_{kind}_{suffix}",)]] = scale*weight
    block = dict(name="long_affine_reciprocal_interval", entries=[[conic.times(1/max(map(abs,row.values())),row)]])
    return conic.model(parent["variables"], [*parent["blocks"],block], parent["equations"], meta), {
        "minimum_rank":a, "rank_sum":n-1, "lift":"pointwise inequality summed over every long affine factor"}


def local_checks():
    from .polynomial import var
    r, n = var("r"), var("n")
    a = data.AFFINE_MINIMUM
    assert not ((n+a-r)*(r+1)-(a+1)*n-(r-a)*(n-1-r))
    for rank in range(a,57):
        assert F((rank-a)*(56-rank), rank+1) == 57+a-rank-F((a+1)*57,rank+1)
    return dict(symbolic_identity=True, fixed_dimension_ranks_checked=57-a,
                parameter_domain="both parities, every n>=57")
