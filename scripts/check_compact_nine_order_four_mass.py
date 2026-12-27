"""Measure the eliminated D9 branch at the saved remainingOpenings1sdp decimal point."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from check_compact_nine_energy_results import bind, load, ROOT, RESULTS, SOURCES
from solve_compact_distance_lp import inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.set_int_max_str_digits(300000)
    sys.path.insert(0, str(ROOT))
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    out = parser.parse_args().out.resolve()
    assert out.parent == RESULTS and not out.exists()
    for src in (__file__, repair.__file__, conic.__file__, Path(__file__).with_name(
            "check_compact_nine_energy_results.py"), ROOT/"research/global_formulation/compact_nine_remaining.md"):
        bind(Path(src))
    audit = load(RESULTS/"compact_nine_prism_results_20261227.json")
    cover = audit["order_four"]
    assert audit["status"] == "AUDITED_PRISM_REGIONS"
    assert cover["full_cover_by_this_tree"] and not cover["unresolved"] and len(cover["selected"]) == 12
    home = RESULTS/"compact_distance_20261223/n9/remainingOpenings1sdp"
    point = load(home/"literal1/result.json")
    assert point["cone_counts"]["negative_matrix"] and point["cone_counts"]["negative_scalar"]

    def verified(file):
        path = home/file
        bind(path, point["source_sha256"][str(path.relative_to(ROOT))])
        return path

    names = repair.variable_order(verified("ready1/equilibrated.exact.json"))
    vector, phase = conic.native_vector(verified("native1/native.result"))
    assert phase == point["origin"]["phase"] and vector.pop() == Q(point["origin"]["native_margin"])
    free = dict(zip(names, vector, strict=True))
    assert len(free) == len(names)
    maps = load(verified("ready1/equilibrated_substitutions.exact.json"))

    def value(key):
        return conic.value({k: Q(v) for k, v in maps[key].items()}, free)

    d, e = value("N_D9"), value("N_E8")
    assert d == Q(point["frame_masses"]["N_D9"]) > 0
    assert e == Q(point["frame_masses"]["N_E8"]) == 1-d
    finite = value("flow_D9_wall_6_0_mass")
    pure = value("flow_D9_wall_2_1_mass")
    assert d == finite + pure and value("flow_D9_wall_2_0_mass") == 0
    assert value("shared_wall_D9_6_label5_mass") == 0
    b0, b2 = (value(f"law_D9_1_3_left_{i}_0") for i in (0, 2))
    v = value("normal_product_D9_1_1")
    assert b0 == finite and v == 2*b2 - finite/2
    values = dict(D9=d, E8=e, pure_second=pure, finite_shared=finite,
                  finite_fraction_of_D9=finite/d, B0=b0, B2=b2, V=v)
    approx = {k: float(x) for k, x in values.items()}
    with out.open("x") as stream:
        json.dump(dict(status="SAVED_POINT_DIAGNOSTIC_ONLY", source_sha256=SOURCES,
                       exact={k: str(x) for k, x in values.items()}, approx=approx,
                       independent_author_review="pending", accepted_bounds_changed=False),
                  stream, indent=2)
    print(approx)


if __name__ == "__main__":
    main()
