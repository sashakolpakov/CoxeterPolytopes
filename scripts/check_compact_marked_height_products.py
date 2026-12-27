"""Price joint wall containment and check its factors at every compact H8 vertex."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from register_compact_tight_all_label_radius import CHILD as PARENT, ROOT, inherited_lock, read


def h8_control():
    import check_compact_wall_example as fixture

    field, _, dot, walls, gram, vertices, rays, norms, _ = fixture.example()
    tested = 0
    for frame, incident in enumerate(vertices):
        local = [[gram[i][j] for j in incident] for i in incident]
        inverse = fixture.inverse(local, field)
        assert all(local[i][i] == 2 for i in range(len(incident)))
        for endpoint in (32, 33):
            direct = [-dot(rays[endpoint], walls[i]) for i in incident]
            time = -dot(rays[endpoint], rays[frame])
            assert time.sign() > 0
            coeff = [2 * sum(k*h for k, h in zip(row, direct, strict=True)) for row in inverse]
            for hi, xi in zip(direct, coeff, strict=True):
                assert hi.sign() >= 0 and (xi-hi).sign() >= 0
                # Compare a and l after squaring and cancelling positive endpoint factors.
                assert (2*time*time-norms[frame]*hi*hi).sign() > 0
                tested += 3
    assert tested == 41*2*8*3
    return dict(dimension=8, diameter_endpoints=[32, 33], vertex_frames=41, factor_sign_checks=tested)


def price(rows, point):
    from research.global_formulation import conic

    negative = {}
    minimum, at = None, None
    for block in rows:
        v = conic.value(block["entries"][0][0], point)
        if minimum is None or v < minimum:
            minimum, at = v, block["name"]
        if v < 0:
            negative[block["name"]] = v
    return dict(tested=len(rows), negative=len(negative), minimum=minimum, minimizer=at,
                negative_prices=negative)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import compact_marked_height_products as ext, conic, solver_gate as gate

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    path = (ROOT / parser.parse_args().out).resolve()
    assert path.parent == ROOT / "results" and not path.exists()
    digest = gate.file_digest(PARENT / "model.json")
    gate.check_registered_input(digest, PARENT / "registration/result.json")
    sources = [Path(__file__).resolve(), Path(ext.__file__).resolve(), ROOT/ext.NOTE,
               PARENT/"model.json", PARENT/"registration/result.json",
               ROOT/"scripts/check_compact_wall_example.py", ROOT/"data/known_examples/bugaenko_compact_h8.json",
               ROOT/"scripts/check_arithmetic_dn_opposed_fork_models_20261019.py",
               ROOT/"scripts/repair_compact_transverse_mark_time.py",
               ROOT/"scripts/register_compact_singleton_rotation_sphere.py",
               ROOT/"research/global_formulation/compact_diameter_transverse_mark.py",
               ROOT/"research/global_formulation/compact_diameter_transverse_mark.md"]
    h8 = h8_control()
    by_snapshot, rows = {}, None
    for name in ("smallRadius1", "reducedTime1"):
        dest = PARENT / name
        paths = [dest / "result.json", dest / "original_point.exact.json"]
        sources.extend(paths)
        receipt, raw = [read(p) for p in paths]
        assert receipt["model_sha256"] == digest
        assert conic.digest_bytes(conic.canonical(raw)) == receipt["point_sha256"]
        point = {k: Q(v) for k, v in raw.items()}
        if rows is None:
            rows = ext.build(set(point))
        result = price(rows, point)
        result.update(ext.singleton_controls(point, receipt["law"]))
        result["point_sha256"] = receipt["point_sha256"]
        by_snapshot[name] = result
    small = by_snapshot["smallRadius1"]
    assert small["minimum"] < 0 and max(small["pair_prices"].values()) < 0
    assert small["complement_sum"] < 0
    s, r = Q(137, 201), Q(1, 10000)
    assert 2-1/(1-r)>0 and (1/s**2-1)/4<1
    # Exact rational inner interval for the uniform orientation-mixture exclusion.
    lam = Q(3, 125)
    t = (lam-r/lam)/2
    gap = r*(1-r)/2-(t*s)**2
    assert gap>0 and lam**2>r
    by_cell = Counter()
    for pair in ext.FAMILIES:
        tag = "mark_height_" + "_".join(pair).replace(":", "_") + "_"
        by_cell[tag] = sum(block["name"].startswith(tag) for block in rows)
    assert sum(by_cell.values())==len(rows)
    conic.write_json(path, dict(status="EXACT_COMMON_MARKED_HEIGHT_PRODUCTS_PRICED", h8_control=h8,
         added_products_by_cell=dict(by_cell), parent_model_sha256=digest, known_points=by_snapshot,
         uniform_exclusion_for_all_orientation_mixtures_at_fixed_time=dict(lower_time_open=Q(1,100),
             certified_upper_time_inclusive=lam, signed_noise_gap_at_upper_time=gap),
         source_sha256={str(p.relative_to(ROOT)): gate.file_digest(p) for p in sources},
         accepted_bounds_changed=False))
    print("Marked-height products", len(rows), "small-radius negative", small["negative"],
          "reduced-time negative", by_snapshot["reducedTime1"]["negative"], flush=True)


if __name__ == "__main__":
    main()
