"""Check the opposite D6 sector and product inequalities for second order four."""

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

    half, rt = R(1)/2, root(2)
    sigma = root((1+rt)/2)
    k = root(1+sigma*sigma)
    t = sigma/k
    radius = R(27)/20
    g = 1/rt
    c5 = cosine(5)
    assert sigma > g
    assert sigma*radius/rt < g/2 + (1+g)/2
    assert t*radius < 1
    assert (sigma*radius*root(R(3)/4) - k/2)/rt < half
    assert R(3)/4 + 1/(4*t*t) < 2*c5*c5

    # The first two stems when the three retained contacts all vanish.
    assert sigma*radius - root((1+radius**2)/2) < half
    tip_zero = 1/root(2*sigma*sigma - 1)
    assert half < sigma*tip_zero/rt < g
    assert half < sigma*root(4*c5*c5-1)-c5 < g

    # In each allowed leaf row only one strict Coxeter gap is needed.
    leaf_gaps = {}
    for m in (5, 7, 8, 9, 10, 11, 12):
        a = cosine(m)
        h = root(3*a*a - 1)
        contacts = (("n1", sigma*h/rt), ("n3", sigma*h-a/2))
        gap = next((
            dict(wall=wall, contact=str(value), orders=[j, j+1])
            for wall, value in contacts
            for j in range(3, 65)
            if cosine(j) < value < cosine(j+1)
        ), None)
        assert gap is not None, (m, h, contacts)
        leaf_gaps[str(m)] = gap

    # The lower bound for a wall closing the same axis at both ends.
    assert sigma * R(98)/100 > 1
    assert 1/rt < 1 < rt < R(3)/2
    assert c5 < root(g) < cosine(6)
    x = R(199)/100
    assert (k+g)/sigma > x
    price = x*(k*x-sigma)/(x*x+1)
    assert price > 1/k
    return dict(
        sinh_radius="27/20", opposite_leaf_gaps=leaf_gaps,
        product_lower_bound=str(1/k), common_wall_product_floor=str(price),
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
        "compact_d9_four_opposite.md", "compact_d9_four_face.md",
        "compact_d9_opening_rows.md", "compact_shared_wall_prism_edges.md",
        "compact_high_second_hub.md", "compact_d9_shared_opening_atoms.md",
    ))
    conic.write_json(out, dict(
        status="EXACT_D9_FOUR_OPPOSITE_ARITHMETIC",
        checks=record, scientific_model_changed=False, accepted_bounds_changed=False,
        scope="Six D6 directions at both order-four prism vertices off n3",
        source_sha256={str(p.relative_to(ROOT)): gate.file_digest(p) for p in inputs},
    ))
    print(record, flush=True)


if __name__ == "__main__":
    main()
