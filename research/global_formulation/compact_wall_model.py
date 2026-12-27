"""Project the local wall-price duals onto the existing compact rank events."""
from fractions import Fraction as Q

from .compact_distances import Model, Row, O
from .compact_distance_marginals import bins, name, first
from .compact_distance_coupling import verify_lower

DESCRIPTION = "research/global_formulation/compact_walls/linear_program.md"


def cost(p, rank):
    tag = name(rank)
    return sum((p.V[f"slot_{tag}_{i}"] for i, r in enumerate(rank) if r), Row())


def build(parent, n, sdp, coverage):
    assert n in (9, 10) and n == coverage["dimension"]
    assert coverage["status"] == "FULL_FAMILY_COVERAGE"
    assert not coverage["uncovered"] and not coverage["unattempted"]
    assert len(coverage["covered"]) == coverage["cases"] == (31 if n == 9 else 30)
    bound = Q(coverage["energy_per_10000"], 10000)
    assert Q(9, 10) < bound <= 1
    p = Model(n)
    for key in parent["variables"]:
        p.var(key)
    p.measure = {k: list(v) for k, v in parent["metadata"]["moment_coordinates"].items()}
    p.B, p.eq = list(parent["blocks"]), list(parent["equations"])
    p.labels = list(parent["metadata"]["equality_labels"])
    eq = {"bin_total": bound, **{f"bin_energy_{r}": O for r in range(1, n+1)}}
    terms = []
    for rank in bins(n):
        tag = name(rank)
        if rank[0] == 0 and rank[1] <= 2:
            key = f"opposite_distance_{coverage['energy_per_10000']}_{tag}"
            p.ge(key, cost(p, rank) - bound*p.V["bin_"+tag])
            terms.append((key, O, None))
        else:
            assert "component_exclusion_"+tag in p.labels
            # The other events have mass zero by an inherited equation.
            # Add up the nonnegative slot energies, subtracting the
            # corresponding inherited floor from the zero-event price.
            floor = sum(first(r) for r in rank)
            eq["component_exclusion_"+tag] = floor-bound
            for i, r in enumerate(rank):
                if r:
                    terms.append((f"rank_price_{tag}_{i}", O, None))
    level = parent["metadata"]["uniform_strengthening_level"] + 2
    problem = p.export(level)
    problem["metadata"]["actual_polytope_lift"] = DESCRIPTION
    certificate = dict(bound=bound, cone_terms=terms, equality_multipliers=eq)
    verify_lower(problem, n, certificate)
    return problem, certificate


def raise_energy(point, n, previous, bound):
    vector = dict(point)
    for k in (f"E_A{n}", f"cost_none_A{n}", "slot_0_0_2"):
        assert vector[k] == previous
        vector[k] = bound
    return vector

def scale_certificate(problem, certificate):
    """Expand the identical dual on cosh^2(R) times every normalized coordinate."""
    def scale(row):
        assert 'radius_mass' not in row
        return Row({k or 'radius_mass': Q(v) for k, v in row.items()})

    cones = {b["name"]: b["entries"] for b in problem["blocks"]}
    equations = dict(zip(problem["metadata"]["equality_labels"], problem["equations"], strict=True))
    dual = Row()
    for label, value, test in certificate["cone_terms"]:
        assert Q(value) >= 0 and test is None
        assert len(cones[label]) == 1
        dual += scale(cones[label][0][0])*Q(value)
    for label, value in certificate["equality_multipliers"].items():
        dual += scale(equations[label])*Q(value)
    bound = Q(certificate["bound"])
    assert 0 < bound <= 1
    unit = Row({"radius_mass": O, "": -O})
    for key in problem["variables"]:
        if key.startswith("E_"):
            unit[key] = -O
    final = dual + unit
    expected = Row({"": -O})
    if bound < 1:
        expected["radius_mass"] = O-bound
    assert final == expected
    return dict(normalization=unit, scaled_sum=final, energy_floor=bound,
                lower_cosh_squared=O/(O-bound) if bound < 1 else None,
                strict_feasibility_excluded=bound == O)
