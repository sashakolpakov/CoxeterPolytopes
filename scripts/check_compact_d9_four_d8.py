"""Spectral lower bounds on all sixteen edges beside the order-four D8 face."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
import os
from pathlib import Path
import sys

from check_compact_axis_residual_budget import ROOT, inherited_lock


def verify(C):
    from flint import arb as R, fmpq

    def ball(x):
        x = Q(x)
        return R(fmpq(x.numerator, x.denominator))

    @lru_cache(None)
    def cosine(k):
        return R.cos_pi_fmpq(fmpq(1, k))

    def possible(x):
        """Retain all unresolved angle comparisons, including the infinite tail."""
        if x < 0:
            return False
        if not x > 0:
            return True
        if x > cosine(256):
            return True
        for j in range(3, 257):
            if x < cosine(j):
                return False
            if not x > cosine(j):
                return True
        return True

    def down(x):
        # An outward lower bound for a nonnegative squared tangent.
        a, b = 0, 10**9
        while a + 1 < b:
            m = (a+b)//2
            if x > ball(Q(m, 10**9)):
                a = m
            else:
                b = m
        return Q(a, 10**9)

    for j in range(8):
        for k in range(8):
            expected = (2*(min(j, k)+1) if max(j, k) < 6 else
                        min(j, k)+1 if min(j, k) < 6 else 4 if j == k else 3)
            assert C[j][k] == expected
    q = 1 + R(2).sqrt()
    c = (3+R(2).sqrt()).sqrt()/2
    y = 1/c
    y2 = 1/(c*c)
    assert 1 + 2*q*(1+c) > 1 + 4*q
    half = R(1)/2
    assert 1 < c < R(2).sqrt() and half**2 + cosine(8)**2 + c*cosine(8) > 1+c
    # The old n2 closes directions 1 and 2 at both ends.
    A2 = q*q/2
    assert ((q+1)**2/4 - A2).contains(0)
    floors = {str(i): [down((q+half**2)/A2), down(q/A2)] for i in (1, 2)}
    products = {str(i): down(((q+half**2)*q).sqrt()/A2) for i in (1, 2)}
    rows = []
    envelope = {}
    for cosh, loss in ((Q(5253,5000), Q(161,1000)), (Q(1486,1000),Q(520,1000))):
        assert (cosh-1)/2+(1-1/cosh)**2/4 < loss**2
    assert c < ball(Q(5253,5000))
    k = ((3+R(2).sqrt())/2).sqrt()
    sigma = (q/2).sqrt()
    x = ball(Q(199,100))
    assert k < ball(Q(1486,1000)) and x*(k*x-sigma)/(x*x+1) > ball(Q(744,1000))
    assert 1-Q(744,1000) < Q(507,1000)**2
    assert (k-1)/2 + (k-1)/(k+1)*ball(Q(285,4000)) < ball(Q(507,1000)**2)
    delta = (1-y)/2
    # No D8 attachment and a heavy singleton of order >=5.
    loss_sq = (1-cosine(5)**2)/(1+4*q*cosine(5)**2)
    assert delta+1-(1-loss_sq).sqrt()+(loss_sq/5).sqrt() < ball(Q(161,1000))
    rejected = dict(pivot=0, long_pair=0, old_contact=0, entering_contact=0)
    axes = range(8)
    for i in range(2, 8):
        other = [j for j in axes if j != i]
        D = [[C[j][k] - C[j][i]*C[i][k]/C[i][i] for k in axes] for j in axes]
        assert all(D[j][k] >= int(j == k) for j in other for k in other)
        floors[str(i+1)] = [down(y2), down(y2)]
        products[str(i+1)] = down(y)

        penalties = [161000]

        def consider(labels, orders, contacts, tail=False):
            # labels is a retained D8 contact list, with the released index absent.
            retained = {j: cosine(order) for j, order in labels}
            B = sum((x*ball(D[j][k])*z for j, x in retained.items()
                     for k, z in retained.items()), R(0))
            alpha, beta = contacts
            if any(B+v**2 >= 1 for v in contacts):
                rejected["pivot"] += 1
                return
            K = 1 + 4*q*(alpha**2+beta**2+2*c*alpha*beta)
            tsq = [(K-1+v**2)/(K-B) for v in contacts]
            prod = (tsq[0]*tsq[1]).sqrt()
            if not labels and max(orders) >= 5 and prod > y and all(t > y2 for t in tsq):
                rejected["long_pair"] += 1
                return
            A = (K-B).sqrt()
            shift = sum((ball(C[i][j])*x for j, x in retained.items()), R(0))
            g = (ball(C[i][i]).sqrt()*A - shift)/ball(C[i][i])
            if not possible(g):
                rejected["entering_contact"] += 1
                return
            gam = [retained.get(j, R(0)) for j in axes]
            gam[i] = g
            old = q*gam[0]+(q+1)*(sum(gam[1:6])+(gam[6]+gam[7])/2)
            rho = 2*q*(alpha+c*beta)-old
            if not possible(rho):
                rejected["old_contact"] += 1
                return
            low = [down(t) for t in tsq]
            # Average endpoint comparison on the common wall.
            losses = [(1-ball(down(prod))).sqrt()]
            if not labels and max(orders) >= 5:
                losses.append(ball(Q(161,1000)))
            if not labels:
                # In the edge plane the height is
                # (alpha H1 + beta H0)/s. Bound the signed difference
                # at the same two ends before applying the wall cap.
                inv = 2*q.sqrt()/A
                deficit = 1-inv*(alpha+beta)
                losses.append((deficit+abs(deficit))/2
                              +inv*abs(alpha-beta)*delta+ball(Q(42,100))/A)
                for order, t2 in zip(orders, tsq, strict=True):
                    if order == 3 or not t2 < 1:
                        continue
                    cost = ball(Q(42,100)) if order == 2 else (R(1)/5).sqrt()
                    losses.append(delta+1-t2.sqrt()+cost*(1-t2).sqrt())
            # An integer strict upper bound for the best loss, in millionths.
            a, b = 0, 1000000
            assert any(v < 1 for v in losses)
            while a+1 < b:
                mid = (a+b)//2
                if any(v < ball(Q(mid,10**6)) for v in losses):
                    b = mid
                else:
                    a = mid
            penalties.append(b)
            for j in (0, 1):
                floors[str(i+1)][j] = min(floors[str(i+1)][j], low[j])
            products[str(i+1)] = min(products[str(i+1)], down(prod))
            rows.append(dict(axis=i+1, end_orders=orders, unbounded_tail=tail,
                             retained=[[j+1, k] for j, k in labels], released=str(g),
                             old_n2=str(rho), tanh_squared_lower=low, product_lower=down(prod),
                             mean_loss_millionths=b))

        def ends(labels):
            limit = 5 if labels else 256
            for m in range(3, limit+1):
                consider(labels, [m, 2], (cosine(m), R(0)))
                consider(labels, [2, m], (R(0), cosine(m)))
            if not labels:
                last = cosine(257).union(R(1))
                consider(labels, [257, 2], (last, R(0)), True)
                consider(labels, [2, 257], (R(0), last), True)
            for m, k in product(range(3, 6 if labels else 8), repeat=2):
                consider(labels, [m, k], (cosine(m), cosine(k)))

        ends(())
        for size in (1, 2):
            for subset in combinations(other, size):
                for orders in product((3, 4, 5), repeat=size):
                    ends(tuple(zip(subset, orders, strict=True)))
        envelope[str(i+1)] = max(penalties)
    assert all(len(v) == 2 and all(Q(7, 10) < t < 1 for t in v) for v in floors.values())
    return dict(axes="D8 numbered 1 to 8 as W2,n3,...,n9", ends=["n1", "W1"],
                generic_tanh_squared_lower=down(y2), tanh_squared_lower=floors,
                generic_product_lower=down(y), product_lower=products,
                mean_loss_millionths=envelope,
                retained_outer_cases=rows, discarded_branches=rejected)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    from flint import ctx
    from research.global_formulation import compact_axis_residual_budget as budget, conic, solver_gate as gate
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    out = parser.parse_args().out.resolve()
    assert out.parent == ROOT/"results" and not out.exists()
    doc = ROOT/"research/global_formulation"
    sources = [Path(__file__), ROOT/"scripts/check_compact_axis_residual_budget.py",
               Path(budget.__file__), Path(conic.__file__), Path(gate.__file__)]
    sources.extend(doc/name for name in (
        "data.py", "compact_distances.py", "compact_d9_four_d8.md", "compact_d9_opening_rows.md",
        "compact_d9_shared_opening_atoms.md", "compact_second_pair.md", "compact_e8_two_end.md",
        "compact_diameter_pair.md", "compact_walls/joint_returns.md",
        "compact_d9_four_chord.md", "compact_d9_four_opposite.md",
        "compact_d9_four_envelope.md", "compact_surviving_openings.md"))
    pins = {str(p.resolve().relative_to(ROOT)): gate.file_digest(p) for p in sources}
    ctx.prec = 192
    result = verify(budget.diagram_metric("D", 8))
    assert all(gate.file_digest(ROOT/k) == v for k, v in pins.items())
    status = "D9_ORDER_FOUR_D8_EDGE_OUTER_BOUNDS"
    conic.write_json(out, dict(status=status, source_sha256=pins, scientific_model_changed=False,
        independent_author_review="pending", accepted_bounds_changed=False, **result))
    print(status, result["tanh_squared_lower"], result["product_lower"], result["mean_loss_millionths"],
          "outer cases", len(result["retained_outer_cases"]), flush=True)


if __name__ == "__main__":
    main()
