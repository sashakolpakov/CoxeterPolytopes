"""Strict finite-radius feasibility extension of the compact nine-dimensional flow SDP."""

from copy import deepcopy
from fractions import Fraction as Q

from . import conic


DESCRIPTION = "research/global_formulation/compact_nine_strict.md"
SURVIVORS = frozenset(("D9", "E8:1"))
RADIUS = "strict_cosh_squared_radius"


def prefix(frame):
    return "flow_" + frame.replace(":", "_") + "_"


def build(parent, objective, covered):
    variables = parent["variables"]
    metadata = deepcopy(parent["metadata"])
    assert metadata["threshold"] == metadata["upper_dimension"] == 9
    covered = set(covered)
    assert len(covered) == 29 and not covered & SURVIVORS
    frames = covered | SURVIVORS
    masses = {prefix(f) + "mass" for f in frames}
    unit, = (block for block in parent["blocks"] if block["name"] == "flow_unit")
    assert unit["entries"] == [[{"": Q(1), **dict.fromkeys(masses, -Q(1))}]]
    energies = {name for name in variables if name.startswith("E_")}
    assert objective == {"": Q(1), **dict.fromkeys(energies, -Q(1))}
    assert RADIUS not in variables
    owners = {}
    for f in sorted(frames):
        for name in variables:
            if name.startswith(prefix(f)):
                assert name not in owners
                owners[name] = f
    assert set(owners) == {name for name in variables if name.startswith("flow_")}
    absent = [name for name in variables if owners.get(name) in covered]
    counts = {name[2:] for name in variables if name.startswith("N_")}
    assert counts == {name[2:] for name in energies} and {"A1", "D9", "E8"} <= counts
    zero_components = [name for name in variables if name.startswith(("E_", "N_"))
                       and name[2:] not in {"A1", "D9", "E8"}]
    zero_names = absent + zero_components
    surviving_mass = {"": -Q(1), **{prefix(f) + "mass": Q(1) for f in sorted(SURVIVORS)}}
    extra_equations = [surviving_mass, *({name: Q(1)} for name in zero_names)]
    block = {"name": RADIUS, "entries": [[objective, {"": Q(1)}], [{"": Q(1)}, {RADIUS: Q(1)}]]}
    assert not any(b["name"] == RADIUS for b in parent["blocks"])
    assert len(metadata["equality_labels"]) == len(parent["equations"])
    metadata["equality_labels"] += ["strict_surviving_frame_mass"] + ["strict_zero_" + name for name in zero_names]
    metadata["moment_coordinates"]["marked_vertex"].append([[RADIUS], RADIUS])
    metadata["actual_polytope_lift"] = DESCRIPTION
    metadata["uniform_strengthening_level"] += 1
    result = conic.model([*variables, RADIUS], [*parent["blocks"], block],
                         [*parent["equations"], *extra_equations], metadata)
    return result, dict(frames=len(frames), eliminated_frame_coordinates=len(absent),
                        eliminated_component_coordinates=len(zero_components),
                        new_equations=len(extra_equations), new_psd_orders=[2])


def local_check(fixture):
    field, _, dot, _, _, _, rays, norms, actual = fixture.example()
    tests = {}
    for index, (_, z, energy, height) in actual.items():
        assert dot(z, rays[index]) == height
        t = (height * height) / (-dot(z, z) * norms[index])
        gap = 1 - energy
        assert gap.sign() > 0 and t.sign() > 0 and gap * t == field(1)
        # The occupation is the point mass at this maximum. All weighted
        # integrals attributed to an absent event vanish identically.
        masses = [int(i == index) for i in range(len(rays))]
        assert sum(masses) == masses[index] == 1
        assert sum((m * energy for i, m in enumerate(masses) if i != index), field(0)) == 0
        tests[index] = dict(energy=energy.encoded(), cosh_squared=t.encoded(),
                            determinant=(gap * t - 1).encoded())
    assert len(tests) >= 2
    return tests
