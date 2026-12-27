"""Local ideal-vertex inequalities from the verified Part III working tree.

The caller verifies the source archive and replay receipts. No upstream
driver is run here. Only position indices, never proof coefficients or
reported margins, enter the extracted charts.
"""
import builtins
from fractions import Fraction as Q
import json
from types import ModuleType, SimpleNamespace

ZERO = Q(0)
ONE = Q(1)


def _helpers(directory):
    # Upstream uses absolute sibling imports with generic names. Keep them
    # in a private mapping, without changing sys.path or sys.modules.
    siblings = {}

    def sibling_import(name, globals=None, locals=None, fromlist=(), level=0):
        if not level and name in siblings:
            return siblings[name]
        return builtins.__import__(name, globals, locals, fromlist, level)

    for name in ("geometry", "cert", "supports", "centres", "single"):
        file = directory / (name + ".py")
        module = ModuleType("_ideal_" + name)
        module.__file__ = str(file)
        module.__builtins__ = dict(vars(builtins), __import__=sibling_import)
        # Load the verified source itself, without consulting bytecode caches.
        exec(compile(file.read_bytes(), str(file), "exec"), vars(module))
        siblings[name] = module
    return SimpleNamespace(**siblings)


def _records(directory, stem):
    with (directory / (stem + ".jsonl")).open(encoding="utf8") as stream:
        for line, text in enumerate(stream, 1):
            yield f"ideal/{stem}/{line}", json.loads(text)


def _chart(name, n, t, a, base, rows, s=None, b=ZERO):
    """Rows contain a cap and a probability mixture of one or more positions."""
    assert n == 0 or 22 <= n <= 25
    assert a > 0 and (b > 0 if s else b == 0)
    points = sorted({x for _, terms in rows for x, _ in terms})
    origin = points[0]

    def distance(x, y):
        i, j = x
        k, l = y
        return a * t.d[i][k] + (b * s.d[j][l] if s else ZERO)

    # A direction with multiple terms is the barycenter. Its constant
    # retains the average squared norms rather than the barycenter norm.
    norm = {x: distance(x, origin) for x in points}
    directions, rhs = [], []
    for cap, terms in rows:
        assert sum(w for _, w in terms) == 1 and all(w > 0 for _, w in terms)
        assert all(i in t.ix and (j in s.ix if s else j == 0) for (i, j), _ in terms)
        directions.append(terms)
        rhs.append((sum(w * norm[x] for x, w in terms) + base - cap) / 2)
    gram = [
        [sum(u * v * (norm[x] + norm[y] - distance(x, y)) / 2
             for x, u in left for y, v in right) for right in directions]
        for left in directions
    ]
    return dict(name=name, n=n, kind="ideal", G=gram, b=rhs, budget=ZERO)


def _fork(name, record, helpers):
    t = helpers.geometry.factor(record["row"])
    rows = []
    for _, i, bound in record["terms"]:
        # fork.exclude stores a previous dual coefficient first. A list
        # in column three denotes one indivisible comparison at two sites.
        if isinstance(bound, list):
            (j,) = bound
            length = t.d[i][j]
            assert length > 0
            rows.append(((3 + length) / (1 + length),
                         [((i, 0), length / (1 + length)),
                          ((j, 0), ONE / (1 + length))]))
        else:
            rows.append((Q(bound), [((i, 0), ONE)]))
    return _chart(name, t.rank + 1, t, ONE, ZERO, rows)


def _interval(values):
    lo, hi = map(Q, values)
    assert lo <= hi
    return lo, hi


def _dimension(r, extra=0):
    return 1 + extra + sum(int(t[1:]) for t in r["row"].split("+"))


def _one(n, t, a, base, caps):
    return n, t, a, base, [[v] for v in caps], None, ZERO


def _support(r, h):
    # supports.local, after subdivision of the contact and height boxes.
    (spec,) = [item for item in h.supports.testset if item[5] == r["case"]]
    name, w, outside, _, _, case, _ = spec
    t = h.geometry.factor(name)
    (kl, ku), shifts = h.supports.k2_z(t, r["support"], w)
    l, u = _interval(r["q"])
    lo, hi = _interval(r["h"])
    radii = lo / ku, min(Q(2), hi / kl)
    gaps = [h.cert.scale_interval((l + x - 1, u + y - 1), radii)
            for x, y in shifts]
    return _one(22 if case == "farB" else 0, t, lo, outside,
                h.cert.one(t, hi, gaps, radii[0]))


def _four(r, h):
    # centres.check_four. The one-factor M is a hypothesis on the
    # complementary coordinates in the corresponding threshold test.
    g, c = h.geometry, h.cert
    t = g.factor("F4")
    p, label = r["centre"], r["label"]
    height = 2 * t.m[p] * g.LAB[label][0]
    assert (p, label, height) in ((4, 3, 1), (0, 4, 1), (4, 4, 2))
    gaps = [height * d - 2 for d in t.d[p]]
    if "row" not in r:
        return _one(0, t, height, Q(r["M"]),
                    c.one(t, height, [(z, z) for z in gaps], Q(2)))
    others = r["row"].split("+")
    others.remove("F4")
    s = g.factor(r["factor"])
    assert s.name in others
    k = r["k"]
    x, y = _interval(r["ratio"])
    ranges = [[(v + 2*x*d, v + 2*y*d) for d in s.d[k]] for v in gaps]
    caps = c.grid(t, height, s, 2*y, ranges, Q(2))
    c.farther(caps, s=s, l=k)
    return _dimension(r), t, height, g.vs(others) - s.v, caps, s, 2*x


def _moves(r, h):
    # single.bands and single.consider. The row excludes the moving E8.
    g, c, src = h.geometry, h.cert, h.single
    band, k = r["band"], r["k"]
    assert 100 <= band <= 124
    if band == 124:
        a, b, threshold = Q(2), Q(2), Q("1.756")
    else:
        a, b, threshold = Q(band, 100)**2, Q(band + 1, 100)**2, Q(7, 4)
    t = g.factor(r["factor"])
    remainder = r["row"].split("+")
    assert t.name in remainder
    base = g.vs(remainder) - t.v
    x, y = _interval(r["ratio"])
    point = r["point"]
    assert type(point) is bool and (not point or x == y == 1)
    height = max(ONE, a*x)

    def costs(j):
        return src.costs(t.name, j, a, b, x, y, point)

    caps = [list(rr) for rr in costs(k)]
    c.farther(caps, s=t, l=k)
    if r["stop"] == "variance":
        subset = r["X"]
        assert k in subset and set(subset) <= set(t.w)
        mass = sum(t.w[j] for j in subset)
        lower = max(threshold, threshold + (base + t.v * height - threshold) / mass)
        for j in subset:
            if j != k:
                c.improve(caps, costs(j))
        for row in caps:
            for j in t.w:
                row[j] = min(row[j], row[k] + (ZERO if j in subset else threshold - lower))
    else:
        assert r["stop"] == "first sphere"
    return _dimension(r, 8), g.factor("E8"), a, base, caps, t, height


def _single_end(r, h):
    assert r["case"] == "B13"
    t, s = h.geometry.factor("E8"), h.geometry.factor("B13")
    p = r["centre"]
    radius = {3: ONE, 7: ONE, 8: Q(2)}[p]

    def sphere(i, j, r2):
        gaps = [[(x+y-r2, x+y-r2) for y in s.d[j]] for x in t.d[i]]
        return h.cert.grid(t, ONE, s, ONE, gaps, r2)

    limits = sphere(3, 0, ONE)
    h.cert.farther(limits, s=s, l=0)
    h.cert.improve(limits, sphere(p, 13, radius))
    return 22, t, ONE, ZERO, limits, s, ONE


def _corner(r, h):
    # corner.first and corner.joint. In a low rectangle use the tightened
    # upper height, not the untrimmed upper end in the record.
    g, c = h.geometry, h.cert
    if r.get("case") == "B19+G2":
        t, s = g.factor("B19"), g.factor("G2")
        n, k, p = 22, 0, r["p"]
        l, u = Q(".99"), Q("1.016")
        a, b, x, y = ONE, u, ONE, Q("1.55")
        outside = s.v
    else:
        parts = r["row"].split("+")
        n, k = _dimension(r), r["k"]
        t = g.factor(parts[0])
        outside = g.vs(parts[1:])
        a, b = _interval(r["H"])
        if r["stop"] == "variance":
            l, u = _interval(r["s"])
            # The additional interval slice increases V by 1/4.
            value = Q(r["V"])
            assert value == outside or (
                "A1" in parts and l == u == Q(3, 2) and value == outside + Q(1, 4))
            outside = value
            b = min(b, (g.f2(u) - outside) / t.v)
            assert a <= b == Q(r["upper"])
        else:
            l, u = _interval(r["radius2"])
        if r["stop"] in ("variance", "first"):
            ranges = [(a*d-u, b*d-l) for d in t.d[k]]
            return _one(n, t, a, outside, c.one(t, b, ranges, l, g.f2(u)))
        assert r["stop"] in ("second", "joint")
        s = g.factor(r["second"])
        assert s.name in parts[1:]
        p = r["p"]
        x, y = _interval(r["J"])
        if r["stop"] == "second":
            ranges = [(x*d-u, y*d-l) for d in s.d[p]]
            return _one(n, s, x, outside + t.v - s.v,
                        c.one(s, y, ranges, l, g.f2(u)))

    ranges = [[(a*d + x*e - u, b*d + y*e - l) for e in s.d[p]]
              for d in t.d[k]]
    caps = c.grid(t, b, s, y, ranges, l)
    c.farther(caps, t, k, s, p)
    return n, t, a, outside - s.v, caps, s, x


def charts(work):
    """Yield all local cap charts, with stable one-based source line identifiers."""
    directory = work / "second" / "ideal"
    h = _helpers(directory)
    fork_count = 0
    for name, record in _records(directory, "fork"):
        if "terms" in record:
            yield _fork(name, record, h)
            fork_count += 1
    assert fork_count == 35
    families = (
        ("supports", _support, 96),
        ("four", _four, 139),
        ("moves", _moves, 2093),
        ("single_end", _single_end, 3),
        ("corner", _corner, 2768),
    )
    for stem, reader, count in families:
        seen = 0
        for name, r in _records(directory, stem):
            proof = r.get("proof")
            if not proof:
                continue
            # Keep a subset of simultaneous local caps. The original
            # multipliers and reported objective are not inputs to the LP.
            sites = sorted((i, j) for i, j, _ in proof["w"])
            assert sites and len(set(sites)) == len(sites)
            n, t, a, base, limits, s, b = reader(r, h)
            rows = [(limits[i][j], [((i, j), ONE)]) for i, j in sites]
            yield _chart(name, n, t, a, base, rows, s, b)
            seen += 1
        assert seen == count, (stem, seen)
