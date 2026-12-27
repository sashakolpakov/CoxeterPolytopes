"""Check the hub and both leaves when the pure second closer meets W1 simply."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations_with_replacement
import os
from pathlib import Path
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


def verify():
    from flint import arb as R, fmpq

    def root(x):
        return R(x).sqrt()

    def cosine(m):
        return R.cos_pi_fmpq(fmpq(1, m))

    def rest(x):
        return root(1-x*x)

    def cosh_bound(x):
        return (1+x*x)/(1-x*x)

    rt, half, one = root(2), R(1)/2, R(1)
    c4, c5, c7 = map(cosine, (4, 5, 7))
    t0, t1 = R(".769"), root(R(79)/128)
    z = R(".8947")
    left, right = R("4.959"), R("6.1")
    assert 15*left**2-56*left-R("91.25") < 0
    assert root(right**2-1)-R(".917")*right > R(".42")
    assert t0*root(right**2-1)-right/rt < rest(t0)/2
    assert (root(left**2-1)-R(".42"))/left > z
    assert (rt*z+root(5)*rest(z))/root(7) < R(".856")
    assert (rt*z+root(7)*rest(z))/3 < R(".816")
    assert cosh_bound(R(".856")) < R("6.49")
    assert cosh_bound(R(".816")) < R("4.99")

    def lower(h, k, square):
        assert 0 < k < z*root(square) and k*k < square, (h, k, square)
        return h-z*k-rest(z)*root(square-k*k)

    def contact(t, time, first):
        return (t*time-first)/rest(t)

    def hub(x):
        return root(14*x*x+2*x-half)

    # P, L, K are the three remaining leaf rows.
    leaves = {
        "P": (R(0), R(0), R(0), -one, R("1.52")),
        "L": (one, R(0), one, -half, R("1.65")),
        "K": (R(0), half, R("3.5"), R(".125"), R("1.37")),
    }

    def leaf(kind, a):
        _, _, linear, constant, _ = leaves[kind]
        return root(R("4.5")*a*a+linear*a+constant)

    def edge_contact(kind, a, x):
        b, c, _, _, _ = leaves[kind]
        return hub(x)*leaf(kind, a)-(7*x+half)*(a+c)-(x+half)*b

    assert R("4.5")*c7+1 > R("4.99")
    time = root(R("4.5")*c5*c5+2*c5)
    assert half < contact(t0, time, (c5+1)/rt)
    assert contact(t1, time, (c5+1)/rt) < c4
    # Simple at 7, and the two double attachments.
    assert R("4.5")/rt+R("3.5") > R("4.99")
    assert rt*(R("2.25")+R("3.5")/rt) > R("4.99")
    assert R("5.5") > R("4.99")
    # In the H4 face, project the sole order-five wall off 7,8,9.
    square = 1-R("1.5")*c5*c5
    assert 0 < square < R(".136")**2
    assert lower(leaf("P", c5), c5, 3*c5*c5) > R(".159")
    for kind, (b, c, linear, constant, upper) in leaves.items():
        assert linear**2 > 18*constant
        if kind == "P":
            assert (leaf(kind, upper)-R(".42"))/(root("4.5")*upper) > R(".816")
        else:
            assert (R("4.5")*upper+half*b+R("3.5")*c)/root("2.5") > R("4.99")
        assert edge_contact(kind, upper, c5) < half

    # Exclusions by length at the hub. The rows are ordered as in
    # check_compact_order_nine_branch.py.
    g = R(".809")
    assert g < c5 and c7 > R(".9")
    rows = [
        (14*c4+R("9.5"), R(19)/28), (14*c4+7*(c4+half), R(3)/4),
        (12*c4+7, R(6)/7), (14*c4+2*c4, R(6)/7),
        (7*c4+2, R(13)/14), (7*(c4+half)+7, R(3)/4),
        (7*(g+half), g*g+R(".25")), (14*g+2, R(5)/7),
        (14*g+R("4.5"), R(19)/28), (14*g+7, half),
        (14*g+7*R(".866"), R(3)/4),
    ]
    for p, cost in rows:
        assert p*p > 14*R("6.49")**2*(1-cost), (p, cost)
    # Hub with two simple leaves, or one leaf of order 3, 4 or 5.
    for x, total, cost in ((c4, one, half), (g, half, R(".25")),
                           (g, c4, half), (g, c5, c5*c5)):
        norm2 = 14*(x+total/2)**2 + cost
        assert lower(root(norm2-1), 2*x+total, norm2) > R(".42")
    assert rest(c5)/root(5) < R(".263") and rest(c7)/root(5) < R(".202")
    assert (14*g+6)/root(14) > R("4.62") and R(".856")/root(14)/rt < R(".229")
    assert root(1-(R(4)/7)/R("4.62")**2)-R(".492")/R("4.62") > R(".856")
    assert 20/root(8) > R("6.49")
    assert rest(1/R("1.04")) < R(".277")
    for x, cap in ((g, R(".263")), (one, R(".277")), (R("1.04"), R(".42"))):
        assert (root(14*x*x-1)-cap)/(root(14)*x) > R(".856")
    assert rest(cosine(8))/root(5) < R(".172")
    assert (leaf("P", cosine(8))-R(".172"))/(root("3.5")*cosine(8)) > R(".856")

    # Sole leaf at order seven. Combine its ridge with the W1 contact.
    time = leaf("P", c7)
    coeff = c7/rt
    dmin, dmax = contact(t0, time, coeff), contact(t1, time, coeff)
    assert dmin > R(".96") and dmax < R("1.04") and R(".96")*R("1.04") < 1
    assert rest(R(".96"))/root(5) < R(".275") and rest(1/R("1.04")) < R(".275")
    extra = R(".192")/rest(t0)
    k = c7 + extra/rt
    norm2 = k*k + extra*extra/2 + (5+R(".08"))*coeff*coeff
    seventh_gap = lower(time+t0*extra, k, norm2) - (4*rest(c7)/root(5)+R(".275"))/5
    assert seventh_gap > 0, seventh_gap

    for x, y, cap in ((R(".9"), R(".9"), R(".202")),
                      (one, 1/R("1.05"), rest(1/R("1.05")))):
        assert lower(hub(x), 2*x+half, hub(x)**2+1+y*y-2*x*y) > cap
    lo, hi = R("1.05"), R("1.24")
    assert (14*hi+1)/root(8) > R("6.49")
    assert lower(hub(lo), 2*lo+half, hub(lo)**2+1) > R(".28")
    # A closer touching the opposite leaf cannot survive.
    assert edge_contact("K", R("1.37"), R("1.14")) < half
    assert cosh_bound(R(".844")) < (14*R("1.14")+1)/root(8)
    tail2 = 1-z*z-(root(7)*R(".844")-rt*z)**2/5
    assert (root(7)*R(".856")+root(2*tail2))/3 < R(".809")
    assert cosh_bound(R(".809")) < (R("4.5")*R("1.30")+R("1.75"))/root("2.5")
    assert edge_contact("K", R("1.30"), hi) < half
    assert edge_contact("K", R("1.03"), lo) > 0
    assert rest(1/R("1.03")) < R(".240")
    for v, c in ((R(".9"), R(".202")), (one, R(".240"))):
        assert leaf("K", v)-root("4.5")*(v+half)*R(".816") > c

    # For either remaining leaf, only hub contacts 0 and 1/2 are possible.
    pair_bound = root((2-2*c4)/5)
    for kind, threshold in (("P", R("1.36")), ("L", R("1.49"))):
        b, _, _, _, top = leaves[kind]
        assert edge_contact(kind, top, hi) < 1
        assert edge_contact(kind, threshold, hi) < c4
        assert R(".28")+leaf(kind, threshold)-root("4.5")*threshold*R(".816")-b*t1/rt > pair_bound
        assert edge_contact(kind, one, hi) < 0

    def leaf_data(kind, e, x):
        # Positive root of B^2 Q(a) = ((7x+1/2)a + b(x+1/2) + e)^2.
        b, _, _, _, _ = leaves[kind]
        h2 = hub(x)**2
        slope = 7*x+half
        shift = b*(x+half)+e
        linear = 2*slope*shift-b*h2
        scale = h2-2
        const = shift*shift+(1-b/2)*h2
        a = (linear+root(linear**2+4*scale*const))/(2*scale)
        return a, b, leaf(kind, a), e

    def excluded_w1(data):
        a, b, h, _ = data
        return (b > 0 and contact(t0, h, (a+1)/rt) > half
                and contact(t1, h, (a+1)/rt) < c4)

    def price(x, first, second):
        if excluded_w1(first) or excluded_w1(second):
            return "gap_to_first_wall"
        a, b, h, e = first
        u, v, w, f = second
        d = h*w - R("3.5")*a*u - (b*u+v*a+b*v)/2
        if d < 0 or 0 < d < half or half < d < c4:
            return "leaf_spectrum"
        if not d > half:
            return None
        # A finite contact above 1/2 has order at least four.
        bounds = [pair_bound]
        if not d < 1:
            top = d.upper() + R("1e-20")
            assert top > 1
            bounds.append(2*root((top-1)/(top+1)))
        time = h+w
        k = a+u+(b+v)/2
        if all(lower(time, k, time*time+2-2*d) > bound for bound in bounds):
            return "sum_of_leaves"
        # Add the foot bound at the hub. Both leaves retain n7 orthogonally.
        y = 1/x
        H = hub(x)+time/2
        norm2 = H*H+1+(2-2*d)/4-(e+f)+y*y-2*x*y
        if all(lower(H, 2*x+half+k/2, norm2) > rest(y)+bound/2 for bound in bounds):
            return "hub_and_leaves"
        return None

    # Closed interval cells. The four choices of row and contact at a leaf
    # give ten unordered pairs, including both equal rows and equal contacts.
    n = 4096
    pairs = {}
    options = (("P0", "P", R(0)), ("P3", "P", half),
               ("L0", "L", R(0)), ("L3", "L", half))
    for i in range(n):
        x = (lo+(hi-lo)*i/n).union(lo+(hi-lo)*(i+1)/n)
        cases = [(name, leaf_data(kind, e, x)) for name, kind, e in options]
        for (label, first), (other, second) in combinations_with_replacement(cases, 2):
            why = price(x, first, second)
            assert why, (i, x, label, other, first, second)
            pairs.setdefault(label+"_"+other, Counter())[why] += 1
    assert len(pairs) == 10 and all(sum(counts.values()) == n for counts in pairs.values())
    return dict(axis_floor=str(z), seventh_gap=str(seventh_gap),
                hub_rows=len(rows), subintervals=n, pair_checks=pairs)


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
    record = verify()
    inputs = [Path(__file__).resolve(), ROOT/"scripts/check_compact_axis_residual_budget.py"]
    inputs.extend(ROOT/"research/global_formulation"/name for name in (
        "compact_d9_pure_simple.md", "compact_order_nine_branch.md", "compact_d9_simple_second.md",
        "compact_high_second_hub.md", "compact_d9_opening_rows.md", "compact_hub_circuit.md",
        "compact_second_pair.md", "compact_surviving_openings.md", "compact_d9_second_bond_gap.md",
    ))
    conic.write_json(out, dict(
        status="EXACT_D9_PURE_SIMPLE_PAIR_ARITHMETIC",
        checks=record, scientific_model_changed=False, accepted_bounds_changed=False,
        scope="Pure second wall with simple contact to first entering wall",
        source_sha256={str(p.relative_to(ROOT)): gate.file_digest(p) for p in inputs},
    ))
    print(record, flush=True)


if __name__ == "__main__":
    main()
