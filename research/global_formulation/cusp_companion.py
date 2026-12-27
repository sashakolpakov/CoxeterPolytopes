"""One scalar consequence of the full cusp rank partition.

At total affine rank R>2, a factor of rank R-1 occurs at most once and
its complement has rank one. Counting all rank-one factors therefore
bounds the count of all factors of rank R-1 in the same cusp population.
"""
from . import conic, data

SOURCES = ("research/global_formulation/cusp_rank_lift.py",)


def local_checks():
    # For every admissible number of penultimate factors the residual
    # after one such factor is exactly one and cannot split any further.
    for total in range(3, 57):
        penultimate = total - 1
        assert total // penultimate == 1 and total % penultimate == 1
    return dict(residual_rank=1, pointwise_domain="integer R>2", fixed_total=56)


def extend(parent):
    meta = parent["metadata"]
    n = meta["threshold"]
    if n != 57 or meta["upper_dimension"] != n:
        raise ValueError("The registered bin layout here is for dimension 57")
    slots = {tuple(m): v for m, v in meta["moment_coordinates"]["projected_ideal_vertices"]}
    row = {slots[(f"u_{k}{r}",)]: 1 for k,r in data.affine_types() if r == 1}
    long = [w for w in meta["cusp_rank_lift"]["weights"] if w["rank"] == n-2]
    if not row or {w["family"] for w in long} != {"A", "B", "C", "D"}:
        raise ValueError("Incomplete affine type coverage for the rank-one companion")
    row.update({w["variable"]: -1 for w in long})
    block = dict(name="cusp_penultimate_rank_needs_rank_one", entries=[[row]])
    return conic.model(parent["variables"], [*parent["blocks"],block], parent["equations"],meta), {
        "parent_units":"both populations integrated count/n on the ideal measure",
        "uniform_inequality":"number of rank-one factors >= number of rank-(n-2) factors"}
