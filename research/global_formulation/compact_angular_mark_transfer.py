"""Count the energy of a selected rank-eight block on its full transverse face."""
from fractions import Fraction as Q
from itertools import combinations

from . import compact_angular_product_counts as products
from .compact_angular_product_counts import am, child, join, MARK, PRODUCT, H4
from .compact_angular_signs import combine

DESCRIPTION = "research/global_formulation/compact_angular_mark_transfer.md"
SUPPLEMENTS = (products.DESCRIPTION, *products.SUPPLEMENTS,
               "research/global_formulation/compact_angular_product_counts.py")
NAMES = ["transverse_"+s for s in ("e_mark", "h_mark", "e_other", "h_other", "height_other")]


def extension(n):
    assert n in (8, 9, 10)
    g = n-7
    a, b, c, d, u = ({s: 1} for s in NAMES)
    marks, other, lower = {}, {}, {}
    for m in range(8, n+1):
        prefix = "" if m == n else f"walks_{m}_"
        marks[prefix+MARK] = 1
        other[prefix+MARK] = -2
        other[prefix+PRODUCT] = 1
        if m != n-1:
            lower[prefix+MARK] = -2
            lower[prefix+PRODUCT] = 1
    ordinary = {PRODUCT: 1, MARK: -2}
    dz = combine((1, marks), (-1, {MARK: 1}))
    du = combine((1, u), (-1, ordinary))
    scope = am.scope(n, False)
    e = {join("energy", k, child.E8): 1 for k, types in scope.items() if child.E8 in types}
    h = {join("charge", k, H4, H4): 1 for k, types in scope.items()
         if H4 in types and am.types_together(n, k, H4, H4)}
    assert h and e
    rows = []

    def require(label, *terms):
        r = combine(*terms)
        if r:
            rows.append(("ge", "transverse_"+label, r))

    require("lower", (1, u), (-1, lower))
    require("upper", (1, other), (-1, u))
    require("outside", (1, du))
    require("mass", (1, {"total": 1}), (-41, marks), (-21, u),
            (-1, a), (-1, b), (-1, c), (-1, d))
    require("e", (1, e), (-1, a), (-1, c))
    require("h", (1, h), (-1, b), (-1, d))
    # Select either or both sources of vertices on each transverse face.
    for i, j in ((1, 0), (0, 1), (1, 1)):
        require(join("e_transverse", i, j), (8, e), (-8*g*i, a), (-8*g*j, c),
                (26*g*i, dz), (13*g*j, du))
        require(join("h_transverse", i, j), (8, h), (-8*g*i, b), (-8*g*j, d),
                (13*g*i, dz), (34*g*j, du))

    # Cauchy on the marked triple with weights (s,1,1), or on the
    # unpaired pair with weights (s,1). Costs on E8 and H4 are 1 and k.
    t = Q(143, 8)
    require("pair", (4, a), (-135, marks))
    for j, (k, s) in enumerate(((Q(1, 4), Q(1, 4)), (Q(1), Q(3, 4)), (Q(4), Q(2)))):
        price = (s*s+4*t*(1+s))/(2+s*s/k)-2-k
        require(join("three", j), (1, a), (k, b), (-price, marks))
    for j, s in enumerate((Q(1, 2), Q(1), Q(2))):
        k = s*s
        price = (s*s+1+2*t*s)/(1+s*s/k)-1-k
        require(join("two", j), (1, c), (k, d), (-price, u))
    assert len(set(tag for _, tag, _ in rows)) == len(rows)
    return list(NAMES), rows


def control(fixture):
    F, _, dot, _, G, V, rays, norms, actual = fixture.example()
    types = sorted(set().union(*am.scope(8, False).values()))
    tips, double = [], []
    for i, walls in enumerate(V):
        parts = sorted(T for T, _ in am.match_components(walls, G, types))
        if parts == [child.E8]:
            tips.append(i)
        elif parts == [H4, H4]:
            double.append(i)
    assert len(tips) == 2 and len(double) == 1
    q, = double
    t = F(9, 4)
    for i, j in combinations(tips+[q], 2):
        cosine = t if q in (i, j) else 2*t-1
        product = -dot(rays[i], rays[j])
        assert product.sign() > 0 and product*product == norms[i]*norms[j]*cosine*cosine
    names, rows = extension(8)
    tested = 0
    for _, z, *_ in actual.values():
        delta = -dot(z, z)
        height = [dot(z, p)*dot(z, p)/norm for p, norm in zip(rays, norms, strict=True)]
        e = sum((height[i]-delta for i in tips), F(0))
        h = height[q]-delta
        point = dict(zip(names, [e, h, F(0), F(0), F(0)], strict=True))
        point.update({MARK: delta, PRODUCT: 2*delta, "total": sum(height, F(0)),
                      join("energy", 1, child.E8): e, join("charge", 2, H4, H4): h})
        for kind, tag, row in rows:
            assert kind == "ge" and row.keys() <= point.keys(), tag
            assert am.element_value(row, point, F).sign() >= 0, tag
        tested += 1
    assert tested
    return dict(rows=len(rows), variables=len(names), centers=tested, marks=1,
                unpaired_products=0, transverse_dimension=0, checked_cosines=3)
