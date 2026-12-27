"""Check the short-wall comparisons at the D6 corner of the order-four prism."""

from argparse import ArgumentParser
import os
from pathlib import Path
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


def verify():
    from flint import arb as R, fmpq

    def cosine(m):
        return R.cos_pi_fmpq(fmpq(1, m))

    def root(x):
        return R(x).sqrt()

    def tangent(h):
        return h / root(1 + h*h)

    half, rt = R(1)/2, root(2)
    g, c5, c6 = map(cosine, (4, 5, 6))
    H = root(4*g*g + 4*g + half)
    t = (2*g + 1)/(rt*H)
    radius = R(27)/20
    cap = 1 + radius**2
    assert t*radius < 1
    assert cap < 2 + rt
    assert cap < 2*c5**2 + R(3)/4 + c5
    assert cap < 3*c5**2 + half + c5
    assert 4*c5**2 < cap < 4*c6**2
    assert 3*cosine(12)**2 < cap < 3*cosine(13)**2

    def third(h):
        return H*h/rt - root((h*h + 1)/2)

    def tip_contact(m):
        return third(root(2*cosine(m)**2 - 1))

    assert 0 < tip_contact(5) < tip_contact(9) < half
    assert half < tip_contact(10) < third(R(1)) < g

    low = R(98)/100
    stem5 = root(4*c5**2 - 1)

    def leaf(m):
        return root(3*cosine(m)**2 - 1)

    def contact(h, u, c):
        return h*u - c*root(1 + h*h)*root(1 + u*u)

    assert low < leaf(5) < 1 < stem5
    assert tangent(low) > root(R(2)/3)*tangent(radius)
    assert tangent(radius) < H
    assert contact(radius, radius, R(2)/3) < 0
    assert contact(radius, radius, g) < 0
    assert contact(stem5, leaf(5), 1/root(3)) < 0
    assert 0 < contact(stem5, leaf(7), 1/root(3))
    assert contact(stem5, radius, 1/root(3)) < half
    assert 0 < contact(R(1), leaf(5), 1/root(6))
    assert contact(radius, radius, 1/root(6)) < g

    gaps = {}
    for m in (5, 7, 8, 9, 10, 11, 12):
        a, u = cosine(m), leaf(m)
        leading = u*u - a*a/2
        constant = R(1)/4 - a*a/2
        assert leading > 0 > constant
        h = (u + root(u*u - 4*leading*constant))/(2*leading)
        if m == 5:
            assert h > radius
            gaps[str(m)] = dict(height=str(h), reason="beyond_radius")
            continue
        e = third(h)
        gap = next((j for j in range(3, 16) if cosine(j) < e < cosine(j+1)), None)
        assert gap is not None, (m, h, e)
        gaps[str(m)] = dict(height=str(h), third_contact=str(e), orders=[gap, gap+1])
    return dict(
        sinh_radius="27/20", first_tangent=str(t), radius_times_tangent=str(radius*t),
        at_most_one_short_edge=True, possible_releases=[4, 5, 8, 9],
        tip_and_leaf_gaps=gaps,
    )


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out.resolve()
    assert not out.exists() and out.parent == ROOT/"results"
    from research.global_formulation import conic, solver_gate as gate
    from flint import ctx
    ctx.prec = 192
    record = verify()
    inputs = [Path(__file__).resolve(), ROOT/"scripts/check_compact_axis_residual_budget.py"]
    inputs.extend(ROOT/"research/global_formulation"/name for name in (
        "compact_d9_four_face.md", "compact_d9_opening_rows.md",
        "compact_shared_wall_prism_edges.md", "compact_high_second_hub.md",
        "compact_d9_shared_opening_atoms.md",
    ))
    conic.write_json(out, dict(
        status="EXACT_D9_FOUR_FACE_ARITHMETIC",
        checks=record, scientific_model_changed=False, accepted_bounds_changed=False,
        scope="D6 sector in the B3 face at the order-four third neighbor",
        source_sha256={str(p.relative_to(ROOT)): gate.file_digest(p) for p in inputs},
    ))
    print(record, flush=True)


if __name__ == "__main__":
    main()
