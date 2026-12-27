"""Check the midpoint cap at a disjoint second opening with a long attachment."""
from argparse import ArgumentParser
import json
import os
from pathlib import Path
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


def verify():
    from flint import arb as R, fmpq

    def root(x):
        return R(x).sqrt()

    def rest(x):
        return root(1-x*x)

    def cosine(m):
        return R.cos_pi_fmpq(fmpq(1, m))

    half = R(1)/2
    g = R(1013)/1000
    A = 2*g + 1
    h = root(A*A - half)
    h0 = root("8.5")
    rt = root(2)
    maximum = root(R(79)/128)
    low, high = R(".727"), R(".728")
    assert (maximum*h - 3/rt)/rest(maximum) < half
    assert low < A/(rt*h) < 3/(rt*h0) < high
    a = root(R(".026")/R("8.5"))
    z = root((1-a)/(1+a))
    assert rest(z) < R(".324")

    def support(k, square):
        assert 0 < k < z*root(square)
        return z*k + rest(z)*root(square-k*k)

    hub = support(7/root(7*17), 1)
    leaf = support(7/root(9*17), 1)
    mean = support(7/root(9*17), R(8)/9)
    assert hub < R(".856") and leaf < R(".803") and mean < R(".781")

    def contact(t, time, first):
        return (t*time-first)/rest(t)

    def height(x):
        return root(14*x*x + 2*x - half)

    for m, lower in ((5, 3), (7, 4)):
        u = cosine(m)
        time = root(R("4.5")*u*u-1)
        assert cosine(lower) < contact(low, time, u/rt)
        assert contact(high, time, u/rt) < cosine(lower+1)
    x = cosine(5)
    assert cosine(3) < contact(low, height(x), (2*x+1)/rt)
    assert contact(high, height(x), (2*x+1)/rt) < cosine(4)
    assert high*root(R("3.5")+rt) < 1+1/rt

    gaps = []
    for x, y, cap, sharp in (
            (R(".9"), R(".9"), R(".202"), False),
            (R(1), 1/R("1.05"), rest(1/R("1.05")), True)):
        k = 17/(2*h0) if sharp else ((2*x+1)*A + 4*x*(g+1))/(2*h0)
        b = height(x)
        margin = b - support(k, b*b+1+y*y-2*x*y) - cap
        assert margin > 0
        gaps.append(str(margin))

    def f(u):
        return root(R("4.5")*u*u + u - half)

    def d(t, u):
        return contact(t, f(u), (u+1)/rt)

    def e(x, u):
        return height(x)*f(u) - (7*x+half)*u - x - half

    left, right = R("1.134"), R("1.385")
    xmax = (root(8)*(1+hub*hub)/(1-hub*hub)-1)/14
    assert xmax < R("1.24")
    assert d(low, R(".809")) > 0
    assert d(high, left) < half and d(A/(rt*h), right) > cosine(5)
    assert 0 < e(R("1.05"), left) < e(xmax, right) < half, (xmax,e(xmax,right))
    u = R("1.416")
    assert d(high, u) < cosine(6) and d(high, R("1.52")) < R("1.01")
    assert (f(u) - 1/root(20) - high/rt)/(root("4.5")*u) > R(".803")
    return dict(projection_floor=str(z), hub_cap=str(hub), leaf_cap=str(leaf),
                leaf_mean_cap=str(mean), support_margins=gaps, hub_contact_cap=str(xmax),
                last_contact_cap=str(e(xmax,right)))


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out.resolve()
    assert not out.exists() and out.parent == ROOT/"results"
    from research.global_formulation import conic, solver_gate as gate
    from flint import ctx
    ctx.prec = 192
    previous = ROOT/"results/compact_order_nine_branch1_20261226.json"
    prior = json.loads(previous.read_text())
    assert prior["status"] == "EXACT_ORDER_NINE_NECESSARY_TRIANGLE"
    for name in ("scripts/check_compact_order_nine_branch.py",
                 "research/global_formulation/compact_order_nine_branch.md"):
        assert gate.file_digest(ROOT/name) == prior["source_sha256"][name]
    inputs = [Path(__file__).resolve(), previous, ROOT/"scripts/check_compact_axis_residual_budget.py"]
    inputs.extend(ROOT/"research/global_formulation"/name for name in (
        "compact_d9_long_disjoint.md", "compact_order_nine_branch.md",
        "compact_high_second_hub.md", "compact_d9_opening_rows.md",
        "compact_second_pair.md", "compact_d9_second_disjoint_gap.md",
    ))
    record = verify()
    conic.write_json(out, dict(
        status="EXACT_D9_LONG_DISJOINT_MIDPOINT_ARITHMETIC", checks=record,
        scope="Disjoint second opening with long attachment", exclusive_lower="1013/1000",
        scientific_model_changed=False, accepted_bounds_changed=False,
        source_sha256={str(p.relative_to(ROOT)): gate.file_digest(p) for p in inputs},
    ))
    print(record, flush=True)


if __name__ == "__main__":
    main()
