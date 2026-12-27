"""Integer partition inequalities for the ranks of an entire cusp link.

For a link of total rank R=n-1, write r_i=d q_i+s_i with 0 <= s_i < d.
Then sum s_i is nonnegative and congruent to R mod d. It is therefore
at least R mod d. This proof works in every dimension, independently of
the types or number of affine factors. We integrate the inequality over
the same ideal population as the original feature marginals.
"""

from fractions import Fraction as F

from . import conic, data

SOURCES = ("research/global_formulation/cusp_rank_lift.py",)


def residues(ranks, divisor):
    return sum(r % divisor for r in ranks) - sum(ranks) % divisor


def local_checks():
    checks = 0
    for divisor in range(2, 57):
        for total in range(1, 57):
            for last in range(1, total + 1):
                # Induction step for every composition of every rank through 56.
                slack = residues((total - last, last), divisor)
                if slack not in (0, divisor):
                    raise ValueError("A Euclidean division carry is invalid")
                checks += 1
    return dict(induction_steps_checked=checks, single_factor_slack=0,
                dimension_independent_proof="sum(r_i mod d) >= (sum r_i) mod d")


def extend(parent):
    meta = parent["metadata"]
    n = meta["threshold"]
    if n != meta["upper_dimension"] or n != 57:
        raise ValueError("This instantiation uses the dimension-57 rank registry")
    ideal = "projected_ideal_vertices"
    slots = {tuple(m): name for m, name in meta["moment_coordinates"][ideal]}
    known = [(r, slots[(f"u_{k}{r}",)]) for k, r in data.affine_types()]
    long = meta["cusp_rank_lift"]["weights"]
    if {(w["family"], w["rank"]) for w in long} != {
            (k, r) for k in ("A", "B", "C", "D") for r in range(data.AFFINE_MINIMUM, n)}:
        raise ValueError("Missing complete affine rank support")
    counts = known + [(w["rank"], w["variable"]) for w in long]
    new = []
    for d in range(2, n-1):
        remainder = (n-1) % d
        if not remainder:
            continue  # Sum of nonnegative occupation variables.
        row = {slot: F(rank % d) for rank, slot in counts if rank % d}
        row[slots[()]] = -F(remainder, n)
        if not row.keys() <= set(parent["variables"]):
            raise ValueError("Missing ideal population coordinate")
        new.append(dict(name=f"cusp_total_rank_residue_{d}",
                        entries=[[conic.times(1 / max(row.values()), row)]]))
    child = conic.model(parent["variables"], [*parent["blocks"], *new], parent["equations"], meta)
    return child, dict(total_rank=n-1, divisors=[b["name"] for b in new],
                       units="raw integrated component count/n, mass/n on the right")
