"""Charge each common projection only on its own retaining face."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product

from . import compact_angular_paired_balance as pairs
from . import compact_angular_section_balance as sections
from .compact_angular_signs import am, combine, curv, join, walks

DESCRIPTION = "research/global_formulation/compact_angular_nested_balance.md"
SUPPLEMENTS = (*pairs.SUPPLEMENTS, *sections.SUPPLEMENTS, pairs.DESCRIPTION, sections.DESCRIPTION,
               "research/global_formulation/compact_angular_paired_balance.py",
               "research/global_formulation/compact_angular_section_balance.py")
B = Q(479, 70)
FORK = B-Q(28, 70)
GAMMA = {1: Q(522, 1000), 2: Q(502, 1000)}
CAP = {2: Q(9, 16), 3: Q(7, 10)}
# Each option prices the incidences (in A, outside A) of a whole retaining face.
RATES = {
    False: {2: ((Q(348, 1000),)*2, (Q(9, 32), Q(963, 2000))),
            3: ((Q(261, 1000),)*2, (Q(7, 30), Q(522, 1000)-Q(7, 30)))},
    True: {2: ((Q(1, 3),)*2, (Q(1, 4), Q(1, 2))),
           3: ((Q(1, 4),)*2, (Q(1, 6), Q(1, 3)))}}


def check_caps():
    pairs.check_caps()
    E = Q(19, 20)
    for j, b, cut in ((2, Q(390, 1000), Q(880, 1000)), (3, Q(815, 1000), Q(939, 1000))):
        den = 1-(1-b)*E
        assert b*E > cut*den
        for a, alpha, u in ((6, Q(577, 1000), Q(j, 6)), (5, Q(55, 100), Q(j-1, 5))):
            assert a*(1-alpha*alpha)**2 > 8*alpha*alpha and u < alpha < E
            v, w = alpha*u, (1-u)*(E-alpha)
            assert cut > v+w and (cut-v-w)**2 > 4*v*w
            gap = b/(den*den)-(1-u)
            assert gap > 0 and gap*gap*(E-alpha) > alpha*u*(1-u)
        assert (1-CAP[j])**2 <= (1-b)*CAP[j]**2
        for diam in (True, False):
            for a, other in RATES[diam][j]:
                assert 0 < a <= other
                assert 2*a+(j-1)*other >= (1 if diam else 2*max(GAMMA.values()))
                assert 2*j*a >= (1 if diam else 2*CAP[j])


def occurrences(n):
    for c, types in am.scope(n, False).items():
        for T in types:
            if T[1] < n-3:
                continue
            G = curv.weights(T)
            for J in walks.connected(am.data.graph(*T)):
                if n-len(J) in (2, 3) and curv.split(G, J) == (("D", len(J)),):
                    yield c, T, J


def subdiagram(T, J, k):
    G = curv.weights(T)
    smaller, = [K for K in combinations(J, k) if curv.split(G, K) == (("D", k),)]
    return smaller


def surplus(n, c, T, J):
    """Return e_J minus the floor on this occurrence of D_k."""
    k = len(J)
    assert curv.split(curv.weights(T), J) == (("D", k),)
    L, H = walks.principal(T, J)
    assert L == H
    coefficient = sum(map(sum, L))
    assert 3*coefficient == k*(k-1)*(2*k-1)
    weight = pairs.parent.contact.floor(n)*coefficient
    wall = {join("wall", c, T, i, j): (1+(i != j))*L[i][j]
            for i, j in combinations_with_replacement(J, 2) if L[i][j]}
    return combine((1, wall), (-weight, pairs.parent.ordinary(n, c, T)))


def face_terms(n):
    totals = defaultdict(Counter)
    for c, T, J in occurrences(n):
        j = n-len(J)
        marked = (c, T) in ((1, ("D", n)), (2, ("D", n-1)))
        S = surplus(n, c, T, J)
        K = subdiagram(T, J, n-3 if j == 2 else 4)
        subset = surplus(n, c, T, K)
        if j == 2:
            totals["polygon", marked].update(combine((1, S), (-1, subset)))
        else:
            totals["three", marked].update(S)
            totals["fork", marked].update(combine((1, S), (-1, subset)))
    return totals


def rows(n):
    assert n in (8, 9, 10)
    totals = face_terms(n)
    if n != 10:
        # Controls use only inverse positivity and the wall floor.
        for tag in ("polygon", "three", "fork"):
            yield "ge", join("nested_control", tag), combine(
                (1, totals[tag, True]), (1, totals[tag, False]))
        return
    for tag, D in (("height", 20-B), ("projection", Q(439, 500)*Q(400, 19)-FORK),
                   ("diameter", Q(229, 20)-B)):
        diam, branch = tag == "diameter", tag == "projection"
        first = [(-2*D, pairs.ONE)]
        for c, T, i in pairs.extensions(n, ("D", 9)):
            U, S, P, Z = pairs.terms(n, ("D", 9), c, T, i)
            K = subdiagram(T, tuple(range(T[1])), 8)
            middle = surplus(n, c, T, K)
            gamma = Q(1, 2) if diam else GAMMA[c]
            # Removing the fork from both S1 and S2 cancels in their difference.
            first.extend(((1, P if branch else U), (-1, Z if branch else S),
                          (gamma, S), (-gamma, middle)))
        for r, s in product(range(2), repeat=2):
            terms = list(first)
            for k, marked in enumerate((True, False)):
                terms.append((RATES[diam][2][r][k], totals["polygon", marked]))
                terms.append((RATES[diam][3][s][k], totals["fork" if branch else "three", marked]))
            yield "ge", join("nested_balance", tag, r, s), combine(*terms)


def control(fixture):
    """Independently measure all retaining subsets on the compact example."""
    check_caps()
    sample = fixture.example()
    F, _, dot, walls, gram, vertices, *_ = sample
    rp = pairs.parent.contact.rp
    z, _ = rp.rev.compact_incenter_example.center(sample)
    delta = -dot(z, z)
    rho = pairs.parent.contact.floor(8)
    point = rp.control_point(fixture, sample)
    f = [-dot(z, wall) for wall in walls]
    allowed = sorted({t for types in am.scope(8, False).values() for t in types})
    exact, seen = defaultdict(lambda: F(0)), Counter()

    def measure(I):
        inv = fixture.inverse([[gram[i][j] for j in I] for i in I], F)
        e = sum((f[i]*a*f[j] for i, row in zip(I, inv, strict=True)
                 for j, a in zip(I, row, strict=True)), F(0))
        return e - 2*rho*delta*sum(map(sum, inv))

    measured = defaultdict(lambda: F(0))
    for vertex in vertices:
        parts = am.match_components(vertex, gram, allowed)
        # The rank controls supply the ordinary counts. Measure the products
        # of unit wall heights in the same component ordering as the LP.
        for T, nodes in parts:
            if T[1] >= 5:
                for i, j in combinations_with_replacement(range(T[1]), 2):
                    key = join("wall", len(parts), T, i, j)
                    measured[key] += f[nodes[i]]*f[nodes[j]]/2
        for k in (5, 6):
            for I in combinations(vertex, k):
                parts = am.match_components(I, gram, allowed)
                if [T for T, _ in parts] != [("D", k)]:
                    continue
                seen[tuple(sorted(I))] += 1
                K, = [J for J in combinations(I, k-1)
                      if [T for T, _ in am.match_components(J, gram, allowed)] == [("D", k-1)]]
                S, L = measure(I), measure(K)
                assert (S-L).sign() >= 0 and L.sign() >= 0
                if k == 5:
                    exact["nested_control_three"] += S
                    exact["nested_control_fork"] += S-L
                else:
                    exact["nested_control_polygon"] += S-L
    assert {len(I) for I in seen} == {5, 6} and all(a >= 9-len(I) for I, a in seen.items())
    for key, value in measured.items():
        assert point[key] == 0 or point[key] == value
        point[key] = value
    tests = list(rows(8))
    for _, name, row in tests:
        assert am.element_value(row, point, F) == exact[name], name
    return dict(rows=len(tests), faces=len(seen), incidences=sum(seen.values()), cap_checks=4)
