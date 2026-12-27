"""Install the compact P8 facet and P7 ridge, test reflected walls and cap an open edge."""
import argparse
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, arb_mat, ctx
from sympy import Add, Integer, Matrix, Mul, Pow, Rational, cos, eye, pi, simplify, sqrt, sympify, zeros

from check_conway_nine_bugaenko_ridge import CORNER, OLD_FOR_CORNER, SOURCE
from solve_compact_distance_lp import ROOT, inherited_lock


P8 = ROOT / "data/known_examples/bugaenko_compact_h8.json"
P7 = ROOT / "data/known_examples/ft_compact_h7_11.coxiter"
PHI = (1 + sqrt(5)) / 2
BASIS = (1, 2, 3, 4, 5, 6, 7, 9, 8)
OLD = (0, 9, 2, 11, 7, 4, 10, 3, 1)
MIRROR = (8, 7, 6, 5, 4, 3, 2, 1, 0, 10, 9)
CAPS = ("n5", "Y1", "Y7", "Y9", "Y11")


@cache
def enclose(expression):
    if isinstance(expression, (int, Integer, Rational)):
        value = Rational(expression)
        return arb(int(value.p)) / int(value.q)
    if isinstance(expression, Add):
        return sum(map(enclose, expression.args), arb(0))
    if isinstance(expression, Mul):
        out = arb(1)
        for item in expression.args:
            out *= enclose(item)
        return out
    if isinstance(expression, Pow):
        base, exponent = expression.args
        if isinstance(exponent, Integer):
            return enclose(base) ** int(exponent)
        if isinstance(exponent, Rational) and exponent.q == 2:
            return enclose(base).sqrt() ** int(exponent.p)
    raise ValueError(f"Unsupported algebraic expression {expression}")


def enclosure(matrix):
    return arb_mat([[enclose(x) for x in row] for row in matrix.tolist()])


def classify(value, exact):
    if value < -2:
        return "ultraparallel"
    if value > 0:
        return "positive"
    if value.contains(arb(-2)):
        assert simplify(exact() + 2).equals(0)
        return "parallel"
    for m in range(2, 10000):
        angle = -2 * (arb.pi()/m).cos()
        if value > angle:
            return f"between_{m-1}_{m}"
        if not value < angle:
            assert simplify(exact() + 2*cos(pi/m)).equals(0), (str(value), m)
            return m
    raise ValueError(f"Contact order unresolved for {value}")


def candidate(args):
    fixture = json.loads(P8.read_bytes())
    order = fixture["coxeter_relations"]
    source = json.loads(args.ridge.read_bytes())
    ridge_checker = Path(__file__).with_name("check_conway_nine_bugaenko_ridge.py")
    assert source["source_sha256"] == sha256(SOURCE.read_bytes()).hexdigest()
    assert source["checker_sha256"] == sha256(ridge_checker.read_bytes()).hexdigest()
    golden = source["golden_b"]
    n = Matrix(golden["row_coordinates"]).applyfunc(sympify)
    metric = Matrix(golden["metric"]).applyfunc(sympify)
    r = {i: n.row(k) for k, i in enumerate(golden["old_order"])}
    extras = {i: n.row(k + len(r)) for k, i in enumerate(golden["additional_bugaenko_nodes"])}
    r8 = Matrix.vstack(*(r[i] for i in OLD))
    gram8 = Matrix([[Rational(x["a"]) + Rational(x["b"])*PHI for x in row]
                    for row in fixture["wall_gram"]])
    assert gram8.extract(MIRROR, MIRROR) == gram8
    # The facet coordinates below are exact linear combinations of these nine old walls.
    old_exact = Matrix(golden["gram"]).applyfunc(sympify)
    pos = [golden["old_order"].index(i) for i in OLD]
    assert all(simplify(x).equals(0) for x in set(old_exact.extract(pos, pos) - gram8.extract(BASIS, BASIS)))
    assert all(simplify(old_exact[golden["old_order"].index(8), j]).equals(0) for j in pos)
    inverse = gram8.extract(BASIS, BASIS).inv(method="DM")
    coeff = (gram8.extract(range(11), BASIS) * inverse).applyfunc(simplify)
    assert (coeff * gram8.extract(BASIS, range(11)) - gram8).applyfunc(simplify) == zeros(11)
    p8 = coeff * r8
    alpha = r[8]
    caps = Matrix.vstack(r[5], *(extras[i] for i in (1, 7, 9, 11)))
    cap_b = enclosure(caps)
    metric_b = enclosure(metric)
    old_cross = cap_b * metric_b * enclosure(p8).transpose()
    assert all(old_cross[i, j] < -2 for i in range(5) for j in (0, 10))
    # Angle/reflection tests use directed Arb radii. Only overlapping balls need equalities.
    cb = caps * metric * alpha.T
    cap_p8 = caps * metric * p8.T
    ic = enclosure(inverse)
    b_alpha = enclosure(cb)
    basis_old = enclosure(cap_p8.extract(range(5), BASIS))
    basis_reverse = enclosure(cap_p8.extract(range(5), [MIRROR[j] for j in BASIS]))
    cross = basis_old * ic * basis_reverse.transpose() + b_alpha * b_alpha.transpose() / 2

    def exact_cross(i, j):
        return (cap_p8.extract([i], BASIS) * inverse *
                cap_p8.extract([j], [MIRROR[k] for k in BASIS]).T)[0] + cb[i]*cb[j]/2

    cross_orders = [[None]*5 for _ in range(5)]
    cross_intervals = [[str(cross[i,j]) for j in range(5)] for i in range(5)]
    for i in range(5):
        for j in range(i + 1):
            result = classify(cross[i,j], lambda: exact_cross(i,j))
            cross_orders[i][j] = cross_orders[j][i] = result

    # Test the null vectors p-alpha/sqrt(2) over each actual listed vertex p of P8.
    probes = []
    for v in fixture["geometry"]["vertices"]:
        assert len(v) == 8
        extra = next(j for j in range(11) if j not in v)
        s = v + [extra]
        gram_v = enclosure(gram8.extract(s, s))
        dual = gram_v.inv()
        assert dual[8,8] < 0
        scale = (-dual[8,8]).sqrt()
        vals = []
        for perm in (tuple(range(11)), MIRROR):
            c = enclosure(cap_p8.extract(range(5), [perm[j] for j in s])) * dual
            vals.extend(-c[i,8]/scale - b_alpha[i,0]/arb(2).sqrt() for i in range(5))
        probes.append(dict(vertex=v, products=[str(x) for x in vals],
                           strictly_cut=[i for i,x in enumerate(vals) if x>0],
                           strictly_inside=[i for i,x in enumerate(vals) if x<0]))
    def compatible(pair):
        i, j = pair
        if i//5 == j//5:
            return True
        val = cross_orders[i%5][j%5]
        return isinstance(val,int) or val == "ultraparallel"

    maximal = []
    for m in range(1, 1 << 10):
        group = tuple(i for i in range(10) if m & (1<<i))
        if not all(compatible(pair) for pair in combinations(group,2)):
            continue
        if any(all(compatible((min(i,k),max(i,k))) for i in group)
               for k in range(10) if k not in group):
            continue
        escapes = [p["vertex"] for p in probes if set(group) <= set(p["strictly_inside"])]
        maximal.append(dict(caps=group, certified_escaping_p8_vertex_probes=escapes))

    # P7 vertex opposite corner wall 6 and incident with Y7. Its tangent leaving
    # n5 is orthogonal to old n1 and lies in the positive I2(6) plane.
    omega = zeros(1, 10)
    omega[:, :7] = metric[:7, :7].inv().row(CORNER.index(6))
    v = PHI*eye(10).row(9) - sqrt(2*PHI)/2*omega
    tangent = -sqrt(2)*(r[5] + sqrt(3)*r[1]/2)
    null = v + tangent
    all_rows = p8.col_join(alpha).col_join(caps)
    names = [f"P8_{i}" for i in range(11)] + ["alpha1", *CAPS]
    # E7 common walls follow the fixture's P8 numbering. The six unaffected
    # E7 walls, Y7 and n1 form the elliptic support of the escaping edge.
    support = [2,3,4,5,6,9,14,8]
    prod = lambda a,b: (a * metric * b.T)[0]
    assert simplify(prod(v,v)+1) == simplify(prod(tangent,tangent)-1) == simplify(prod(v,tangent)) == 0
    assert all(simplify(prod(p,all_rows.row(i))).equals(0) for i in support for p in (v,tangent))
    ideal_products = enclosure(null) * metric_b * enclosure(all_rows).transpose()
    assert all(ideal_products[0,i]<0 for i in range(17) if i not in support)
    assert simplify(prod(v, r[5])) == 0 and simplify(prod(tangent, r[5])) < 0
    remaining = [i for i in range(17) if i not in support]
    for exponent in range(1,30):
        T = Integer(2)**exponent
        ch, sh = (T + 1/T)/2, (T - 1/T)/2
        cut = sqrt(2)*(sh*v + ch*tangent)
        cut_products = enclosure(cut) * metric_b * enclosure(all_rows).transpose()
        if all(cut_products[0,i]<-2 for i in remaining):
            break
    else:
        raise AssertionError("No admissible rational-parameter radial cap in this range")
    # The new endpoint is ch*v+sh*tangent. It is before the old ideal exit.
    end = ch*v + sh*tangent
    end_products = enclosure(end) * metric_b * enclosure(all_rows).transpose()
    assert all(end_products[0,i]<0 for i in remaining)
    # The second edge leaving the same P7 vertex keeps n5 and drops n1.
    other = -sqrt(2)*(r[1] + sqrt(3)*r[5]/2)
    other_null = v+other
    other_support = [i for i in support if i != 8] + [12]
    assert all(simplify(prod(p,all_rows.row(i))).equals(0) for i in other_support for p in (v,other))
    other_prods = enclosure(other_null) * metric_b * enclosure(all_rows.col_join(cut)).transpose()
    assert all(other_prods[0,i]<0 for i in range(18) if i not in other_support)
    return dict(
        status="17-wall Coxeter chamber, simultaneous compact P8 facet and P7 ridge; 18th wall closes one edge",
        source_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest()
                       for p in (P8,P7,SOURCE,args.ridge,ridge_checker,Path(__file__))},
        coordinate_order=golden["coordinate_order"], metric=golden["metric"], names=names,
        row_coordinates=[[str(x) for x in row] for row in all_rows.tolist()],
        p8_basis_old_numbering=list(zip(BASIS,OLD)),
        p7_p8_cross_products=[[str(old_cross[i,j]) for j in (0,10)] for i in range(5)],
        p8_diagram_involution=MIRROR, cap_order=CAPS,
        reflected_caps_cross_order=cross_orders, reflected_caps_cross_intervals=cross_intervals,
        vertex_probes=probes, maximal_compatible_original_and_reflected_caps=maximal,
        first_escape=dict(null=[str(x) for x in null], elliptic_support=[names[i] for i in support],
                          other_products=[str(ideal_products[0,i]) for i in remaining]),
        additional_cap=dict(exp_distance=str(T), normal=[str(x) for x in cut],
                            finite_new_endpoint=[str(x) for x in end],
                            other_products=[str(cut_products[0,i]) for i in remaining]),
        remaining_escape=dict(null=[str(x) for x in other_null], elliptic_support=[names[i] for i in other_support],
                              other_products=[str(other_prods[0,i]) for i in range(18) if i not in other_support]))


def main():
    inherited_lock()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ridge", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.ridge = (ROOT/args.ridge).resolve()
    out = (ROOT/args.out).resolve()
    if not __debug__ or not out.is_relative_to(ROOT/"results") or out.exists():
        raise ValueError("Use a fresh result under results with assertions enabled")
    ctx.prec = 192
    record = candidate(args)
    with out.open("x") as stream:
        json.dump(record, stream, indent=2)
        stream.write("\n")
    print(record["status"], "reflected completions", len(record["maximal_compatible_original_and_reflected_caps"]),
          "exp_distance", record["additional_cap"]["exp_distance"], flush=True)


if __name__ == "__main__":
    main()
