"""Mean length and tangent Gram bounds in the chamber and its heavy ridges."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations

from . import compact_angular_model as am
from .compact_angular_links import curv, join, pool

DESCRIPTION = "research/global_formulation/compact_angular_descent.md"
SUPPLEMENTS = tuple("research/global_formulation/compact_angular_"+s for s in (
    "mean.md", "turn.md", "groups.md", "retentions.md", "model.md", "links.md",
    "model.py", "retentions.py", "links.py", "curvature.py"))
AXIS = am.down(7-4*am.root(3, True))


def loss(d):
    """Lower bound on 1 - sigma using the maximum over simplex group sizes."""
    assert 7 <= d <= 10
    costs = {a: Q((2*d-a)**2, 2*(d-a)) for a in range(1, 5)}
    sums = [Q(0)]
    for r in range(1, d+1):
        sums.append(max(a*costs[a]+sums[r-a] for a in range(1, min(r, 4)+1)))
    result = Q(d*d, 4)/sums[d]
    if d == 7:
        assert result == Q(294, 2689)
    if d == 8:
        assert result == Q(1, 9)
    return result


def marked_bond(T):
    """Return the unique bond of label four or at least five, if present."""
    pairs = [(min(m, 5), i, j) for i, neighbors in curv.weights(T).items()
             for j, m in neighbors.items() if i < j and m >= 4]
    assert len(pairs) <= 1
    return pairs[0] if pairs else (None, None, None)


def observations(n, mark):
    """Sums of H², a lower bound on Z², and the surviving squared directions."""
    assert mark in (0, 4, 5)
    schema = am.scope(n, False)
    if mark == 0:
        axes = {join("axis", c, T, i): 1 for c, types in schema.items()
                for T in types for i in range(T[1])}
        return {"total": 1}, {"slack": 1}, axes
    mass, height, axes = Counter(), Counter(), Counter()
    for T in curv.schema(n):
        if marked_bond(pool(T))[0] == mark:
            height[join("face_single", n, T)] += 1
    for c, types in schema.items():
        for D in types:
            label, i, j = marked_bond(D)
            if label != mark:
                continue
            mass[join("copies", c, D)] += 1
            if D[1] == 2:
                # Includes the whole unbounded dihedral pool, with its true energy.
                height[join("energy", c, D)] += 1
            else:
                # The only possibilities in rank > 2 have label four or five.
                cosine = am.root(Q(1, 2)) if mark == 4 else (1+am.root(5))/4
                diagonal = 1/(1-cosine*cosine)
                for a in (i, j):
                    height[join("wall", c, D, a, a)] += am.down(diagonal)
                height[join("wall", c, D, i, j)] += am.down(2*cosine*diagonal)
            for k in range(D[1]):
                if k not in (i, j):
                    axes[join("axis", c, D, k)] += 1
            for T in types:
                if am.types_together(n, c, T, D):
                    axes[join("retained_forward", c, T, D)] += 1
    return mass, height, axes


def difference(a, left, b, right):
    out = Counter({key: a*v for key, v in left.items()})
    for key, v in right.items():
        out[key] -= b*v
    return {key: v for key, v in out.items() if v}


def rows(n):
    assert n in (8, 9, 10)
    for mark in (0, 4, 5):
        d = n-2 if mark else n
        if d < 7:
            continue
        mass, height, axes = observations(n, mark)
        yield "ge", join("descent_height", mark), difference(1-loss(d), mass, 1, height)
        yield "ge", join("descent_axes", mark), difference(1, axes, d*AXIS, mass)


def control(fixture):
    """Check the chamber rows and the separate incidence transfers to six-faces."""
    F, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    n = 8
    schema = am.scope(n, False)
    allowed = sorted({T for types in schema.values() for T in types})
    parts = [am.match_components(I, G, allowed) for I in vertices]
    forms = {m: observations(n, m) for m in (0, 4, 5)}
    constraints = list(rows(n))
    assert len(constraints) == 2
    # Find the actual faces by the original wall products, independently of
    # the component labels. The fixture normals have squared length two.
    faces = {(): (0, list(range(len(vertices))))}
    for i, j in combinations(range(len(walls)), 2):
        P = [p for p, I in enumerate(vertices) if i in I and j in I]
        if P and (G[i][j]+1).sign() < 0:
            assert (G[i][j]+2).sign() > 0
            faces[i, j] = (4 if G[i][j]*G[i][j] == 2 else 5, P)
    assert len(faces) > 1
    supports = {L for pieces in parts for _, L in pieces} | (set(faces)-{()})
    inverses = {L: fixture.inverse([[G[i][j] for j in L] for i in L], F) for L in supports}
    edge = {}
    for p, I in enumerate(vertices):
        for i in I:
            q, = [q for q, B in enumerate(vertices) if q != p and set(I)-{i} <= set(B)]
            a = -dot(rays[p], rays[q])/norms[p]
            norm = a*a*norms[p]-norms[q]  # Squared norm of ray[q] - a ray[p].
            assert norm.sign() > 0
            edge[p, i] = q, a, norm
    checked = 0
    for _, z, *_ in actual.values():
        delta = -dot(z, z)
        f = [-dot(z, w) for w in walls]
        products = [dot(z, r) for r in rays]
        H = [x*x/s for x, s in zip(products, norms, strict=True)]
        point = defaultdict(lambda: F(0))
        point["total"] = sum(H, F(0))
        point["slack"] = len(vertices)*delta
        for p, pieces in enumerate(parts):
            c = len(pieces)
            energy = F(0)
            for a, (T, L) in enumerate(pieces):
                assert T in schema[c]
                C = inverses[L]
                v = [sum((x*f[j] for x, j in zip(row, L, strict=True)), F(0)) for row in C]
                e = sum((x*f[j] for x, j in zip(v, L, strict=True)), F(0))
                energy += e
                point[join("copies", c, T)] += H[p]
                point[join("energy", c, T)] += e
                point[join("face_single", n, T)] += delta
                X = F(0)
                for k, i in enumerate(L):
                    x = v[k]*v[k]/C[k][k]
                    point[join("axis", c, T, k)] += x
                    X += x
                    if T != am.BIG:
                        for l in range(k, len(L)):
                            point[join("wall", c, T, k, l)] += f[i]*f[L[l]]/2
                for b, (D, _) in enumerate(pieces):
                    if a != b:
                        point[join("retained_forward", c, T, D)] += X
            assert delta+energy == H[p]

        # Project the actual vector into each face and measure its edge
        # directions directly from the two vertex rays, without inverse duals.
        observed = {m: [F(0), F(0), F(0)] for m in forms}
        for J, (mark, P) in faces.items():
            t = list(z)
            if J:
                for i, row in zip(J, inverses[J], strict=True):
                    q = sum((x*f[j] for x, j in zip(row, J, strict=True)), F(0))
                    t = [x+q*y for x, y in zip(t, walls[i], strict=True)]
            assert all(dot(t, w).sign() == (0 if i in J else -1) for i, w in enumerate(walls))
            height = -dot(t, t)
            assert height.sign() > 0
            on_face = {p: dot(t, rays[p]) if J else products[p] for p in P}
            for p in P:
                assert on_face[p] == products[p]
                observed[mark][0] += H[p]
                observed[mark][1] += height
                for i in set(vertices[p])-set(J):
                    q, a, norm = edge[p, i]
                    x = on_face[q]-a*on_face[p]
                    observed[mark][2] += x*x/norm
                checked += 1
        for mark, triple in forms.items():
            mass, height, axes = (am.element_value(row, point, F) for row in triple)
            M, Z, X = observed[mark]
            assert mass == M and axes == X and (Z-height).sign() >= 0
            assert (Z-height-Q(1, 10**6)*Z).sign() <= 0
        for kind, tag, row in constraints:
            assert kind == "ge" and am.element_value(row, point, F).sign() >= 0, tag
    return dict(rows=len(constraints), centres=len(actual), vertices=len(vertices),
                heavy_faces=len(faces)-1, transferred_incidences=checked)
