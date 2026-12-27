"""Check the diagonal, hub and two leaf comparisons for a simple entering pair."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import os
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


def check_corner_identities():
    # After clearing denominators the identities below have degree at most four.
    # Use s=sqrt(2)*s0, t=sqrt(2)*h*t0 and t2=h/A.
    for A in map(Fraction, range(5, 10)):
        h2 = A*A - Fraction(1, 2)
        t0 = 1/(2*A - 1)
        s0 = (A - 1)*t0
        rho = s0/A
        assert 2*h2*t0*t0 + 2*s0*s0 == 1
        assert 2*h2*t0 == A + s0
        assert 1/A - t0 == s0/A
        assert 1 - 2*h2*(t0*t0 + (s0/A)**2) == rho*rho
        assert 79*(2*A - 1)**2 - 256*h2 == (2*A - 9)*(30*A - 23)
        assert 1 - (A*A + (A - 1/A)**2)/(2*h2) == (A*A-1)/(2*A*A*h2)


def verify():
    from flint import arb as R, fmpq

    def root(x):
        return R(x).sqrt()

    def rest(x):
        return root(1 - x*x)

    def cosine(order):
        return R.cos_pi_fmpq(fmpq(1, order))

    def rho(a):
        return (a - 1)/(a*(2*a - 1))

    def length_cosine(x):
        return (1 + x*x)/(1 - x*x)

    check_corner_identities()
    half = R(1)/2
    rmax = R(7)/72
    split = R(27)/5
    z = root(R(65)/79)
    transverse = R(".421")
    assert rest(z) < transverse
    assert root(R(79)/128)/root(2)/rest(rmax) < R(".56")
    hub_cap, leaf_cap = R(".8395"), R(".798")
    hub_length, leaf_length = R("5.79"), R("4.51")
    diagonal = []
    assert root(2)/15 < R(".095") < rmax
    for bound, ratio in ((rmax, 1 - 1/(4*split*split - 1)), (rho(split), R(1)),
                         (R(".095"), R(1))):
        floor = root((1 - bound)/(1 + bound))
        values = []
        for index, target in ((7, hub_cap), (9, leaf_cap)):
            c = root(2*ratio/index)
            assert 0 < c < floor < 1
            upper = floor*c + rest(floor)*rest(c)
            assert upper < target, (index, upper, target)
            values.append(str(upper))
        diagonal.append(dict(projection_floor=str(floor), hub=values[0], leaf=values[1]))
    assert length_cosine(hub_cap) < hub_length
    assert length_cosine(leaf_cap) < leaf_length

    # Retained A8 and A6+A1+A1 comparisons, with the new length caps.
    a, b = R(".707"), R(".809")
    assert a < cosine(4) and b < cosine(5)
    assert cosine(7) > R(".9")
    assert rest(cosine(5))/root(5) < R(".263")
    assert rest(cosine(7))/root(5) < R(".202")
    assert R("4.5")*cosine(5) + 1 > leaf_length
    assert R("4.5")/root(2) + R("3.5") > leaf_length
    assert R("5.5") > leaf_length
    rows = [
        (14*a + 7, half), (12*a, R(6)/7), (7 + 2*a, R(6)/7),
        (7*a + 1, R(13)/14), (7*(a + half) + 7, R(3)/4),
        (14*b + 2, R(5)/7), (14*b + 6, R(3)/7),
        (14*b + R("4.5"), R(19)/28), (14*b + 7*a, half),
        (7*(b + half), b*b + R(".25")),
    ]
    for p, cost in rows:
        assert p*p > 14*hub_length**2*(1 - cost), (p, cost)

    # Each row gives the two attachment magnitudes b,c, the coefficients
    # of 4.5a^2 + linear*a + constant, the cap and the root bracket.
    leaves = [
        tuple(map(R, row)) for row in (
            ("0", "0", "0", "-1", "1.44", "1.11", "1.12"),
            ("1", "0", "1", "-.5", "1.475", "1.32", "1.34"),
            ("0", ".5", "3.5", ".125", "1.23", "1.12", "1.13"),
        )
    ]
    assert R(".654") < cosine(5)**2
    assert R("4.5")*cosine(5)**2 - 1 < R("1.946")
    assert R("1.946")*R("4.5") > R(".654")*R("3.5")**2
    for i, (b1, c1, linear, constant, top, lo, hi) in enumerate(leaves):
        if i == 0:
            limit = root("4.5")*top
            assert (root(limit*limit - 1) - R(".42"))/limit > leaf_cap
        else:
            assert (R("4.5")*top + half*b1 + R("3.5")*c1)/root("2.5") > leaf_length
        # The sole order-five leaf as hub closer against the opposite leaf.
        for v in (R(0), top):
            q = R("4.5")*v*v + linear*v + constant
            contact = R("3.5")*v + half*b1 + R("4.5")*c1
            assert R("1.946")*q < R(".654")*contact*contact
    v = R(".9")
    assert (root(R("4.5")*v*v - 1) - R(".202"))/(root("3.5")*v) > R(".84")
    for x, margin in ((b, R(".263")), (R(1), R(".42"))):
        pure = root(14)*x
        mixed = (14*x + R("3.5"))/root(14)
        assert (root(pure*pure - 1) - margin)/pure > R(".84")
        assert (root(mixed*mixed - R(".75")) - margin - transverse/2)/mixed > R(".84")

    def hub_height(x):
        return root(14*x*x + 2*x - half)

    def support(x, y):
        k = 2*x + R(".56")
        height = hub_height(x)
        norm2 = height*height + 1 + y*y - 2*x*y
        assert 0 < k < z*root(norm2)
        return height - z*k - rest(z)*root(norm2 - k*k)

    assert (14*R("1.10") + 1)/root(8) > hub_length
    finite = support(v, v)
    assert finite > R(".202")
    dotted = []
    cuts = list(map(R, ("1", "1.065", "1.09", "1.10")))
    for left, right in zip(cuts, cuts[1:]):
        lower = support(left, R(10)/11)
        upper = rest(1/right)
        assert lower > upper, (left, right, lower, upper)
        dotted.append(dict(lower=str(lower), upper=str(upper)))

    x = cosine(5)
    height = hub_height(x)
    slope = 7*x + half
    assert root("4.5")*height > slope
    roots = []
    for b1, c1, linear, constant, top, lo, hi in leaves:
        def contact(v):
            q = R("4.5")*v*v + linear*v + constant
            return height*root(q) - slope*(v + c1) - (x + half)*b1

        assert linear*linear > 18*constant
        assert 1 < lo < hi < top
        assert contact(lo) < 0 < contact(hi) < contact(top) < half
        roots.append(dict(lower=str(lo), upper=str(hi), contact_cap=str(contact(top))))

    # Enclose products using the positive and negative terms separately.
    gaps = {
        (0, 0): (R(0), half), (0, 1): (half, cosine(4)), (0, 2): (None, R(0)),
        (1, 1): (cosine(4), cosine(5)), (1, 2): (R(0), half), (2, 2): (None, R(0)),
    }
    pairs = {}
    for (i, j), (left, right) in gaps.items():
        b1, c1, _, _, _, l1, u1 = leaves[i]
        b2, c2, _, _, _, l2, u2 = leaves[j]
        if i == j:
            lo, hi = (l1 - c1)**2 - 1, (u1 - c1)**2 - 1
        else:
            def positive(v, w):
                p, q = v + c1, w + c2
                return (2*p*q + (3*x + half)*(b1*q + b2*p))/(height*height)

            lo = positive(l1, l2) - u1*c2 - u2*c1
            hi = positive(u1, u2) - l1*c2 - l2*c1
        assert (left is None or left < lo) and lo < hi < right, (i, j, lo, hi)
        pairs[f"{i+1},{j+1}"] = [str(lo), str(hi)]
    return dict(diagonal=diagonal, hub_rows=len(rows), finite_lower=str(finite),
                dotted_bounds=dotted, leaf_roots=roots, forbidden_products=pairs)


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
        "compact_d9_simple_second.md", "compact_high_second_hub.md", "compact_hub_circuit.md",
        "compact_d9_opening_rows.md", "compact_second_pair.md", "compact_surviving_openings.md",
        "compact_d9_second_bond_gap.md", "compact_d9_second_disjoint_gap.md",
        "compact_diameter_pair.md", "compact_walls/joint_returns.md",
        "compact_fork_leaf_circuit.md", "compact_hub_ridge.md", "compact_vertex_ridge.md",
    ))
    conic.write_json(out, dict(
        status="EXACT_D9_SIMPLE_PAIR_LONG_ATTACHMENT_ARITHMETIC",
        checks=record, scientific_model_changed=False, accepted_bounds_changed=False,
        scope="Long attachment of second entering wall with simple contact to first entering wall",
        source_sha256={str(p.relative_to(ROOT)): gate.file_digest(p) for p in inputs},
    ))
    print(record, flush=True)


if __name__ == "__main__":
    main()
