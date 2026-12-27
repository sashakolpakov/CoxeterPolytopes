"""Constraints on the same marked vertex, its complete opposite partitions and its sections."""
from copy import deepcopy
from fractions import Fraction as Q

from . import conic
from .compact_nine_strict import SURVIVORS, prefix
from .compact_wall_flow import components

DESCRIPTION = "research/global_formulation/compact_surviving_openings.md"
HEIGHT = Q(21, 50)


def height_rows(parent, frame, n, h):
    tag = prefix(frame)
    f = [tag + "height_" + str(i) for i in range(n)]
    mass = tag + "mass"
    ge = {}
    for i in range(n):
        ge[tag+f"cap_{i}"] = {mass:h, f[i]:-1}
        for j in range(i+1):
            q = tag + f"square_{j}_{i}"
            ge[tag+f"cap_left_{i}_{j}"] = {f[i]:h, q:-1}
            if i != j:
                ge[tag+f"cap_right_{i}_{j}"] = {f[j]:h, q:-1}
            ge[tag+f"cap_pair_{i}_{j}"] = conic.plus({mass:h*h, q:1}, {f[i]:-h}, {f[j]:-h})
    for name in parent["variables"]:
        if name.startswith(tag+"wall_") and name.endswith("_mass"):
            stem = name.removesuffix("mass")
            for i in range(n):
                ge[stem+f"unit_cap_{i}"] = {name:h, stem+f"height_{i}":-1}
    return ge


def component_rows(frame):
    tag = prefix(frame)
    eq, ge = {}, {}
    for kind, order in components(frame):
        eq["occupation_"+kind] = {"N_"+kind:1, tag+"mass":-1}
        for old, axis in order:
            k = f"{kind}_{axis}"
            eq["occupation_time_"+k] = {"T_"+k:1, tag+f"time_{old}":-1}
            ge["cap_opposite_"+k] = {"wall_scale_"+k:HEIGHT, "T_"+k:-1, "X_"+k:1,
                                     "centre_transverse_"+k:1}
    return eq, ge


def singleton_rows():
    # The spherical E8 link admits no rank-nine spherical connected extension.
    # Its two perpendicular end walls are ultraparallel and share the E8 axis.
    return {
        "singleton_pure_normal":{"normal_product_A1_0_0":1},
        "singleton_pure_centre":{"centre_transverse_A1_0":1},
        "singleton_pure_distance":{"Z_A1_0":1, "T_A1_0":-1},
        "singleton_pure_scale":{"wall_scale_A1_0":1, "N_A1":-1, "Y_A1_0":2},
        "singleton_axis_height":{"X_A1_0":1, prefix("E8:1")+"height_8":-1},
    }


def build(parent, d9, section):
    eq, ge = d9.forms(parent)
    eq.update(singleton_rows())
    for frame in sorted(SURVIVORS):
        e, g = component_rows(frame)
        eq.update(e)
        ge.update(g)
        ge.update(height_rows(parent, frame, 9, HEIGHT))
    ge.update(section)
    meta = deepcopy(parent["metadata"])
    labels = meta["equality_labels"]
    assert not set(labels).intersection(eq)
    assert not {b["name"] for b in parent["blocks"]}.intersection(ge)
    labels.extend(eq)
    meta.update(actual_polytope_lift=DESCRIPTION, uniform_strengthening_level=meta["uniform_strengthening_level"]+1)
    cuts = [dict(name=k,entries=[[v]]) for k,v in ge.items()]
    return conic.model(parent["variables"], [*parent["blocks"],*cuts], [*parent["equations"],*eq.values()], meta), eq, ge


def actual_control(case):
    _, _, dot, walls, gram, vertices, rays, norms, actual = case
    def square(a):
        return a*a
    report = {}
    for i, (_, z, _, w) in actual.items():
        heights2 = [square(dot(z,wall)) * norms[i]/(2*w*w) for wall in walls]
        assert all(dot(z,wall).sign() < 0 and (1-s).sign() >= 0 for s,wall in zip(heights2,walls))
        pure = []
        for a in vertices[i]:
            retained = set(vertices[i])-{a}
            j, = [j for j,v in enumerate(vertices) if j!=i and retained <= set(v)]
            b, = set(vertices[j])-retained
            if any(gram[b][k].sign() for k in retained):
                continue
            # Orthogonality to the retained walls puts the foot on the edge.
            sinh2 = square(dot(rays[i],walls[b]))/(2*norms[i])
            sech2 = norms[i]*norms[j]/square(dot(rays[i],rays[j]))
            assert 1-sech2 == sinh2/(1+sinh2)
            pure.append([a,b])
        assert pure
        report[str(i)] = dict(all_unit_wall_height_squares=[s.encoded() for s in heights2], height_cap=1,
                              perpendicular_edge_distance_identities=pure)
    assert len(report)>=2
    return report
