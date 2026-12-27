"""Check the compact projection inequalities for a common opposite wall."""
from fractions import Fraction as Q
from itertools import combinations, product

from check_compact_projection import hi, lo, J_lower, T


def weights(root):
    return {3: Q(1, 4), 4: Q(1, 2), 5: (3+root(5))/8}


def diagram(labels):
    if labels == 'D4':
        return [(0, i, 3) for i in range(1, 4)]
    return [(i, i+1, int(label)) for i, label in enumerate(labels)]


def gram_inverse(n, edges, root):
    rows = [[Q(int(i == j)) for j in range(n)]*2 for i in range(n)]
    for i, j, label in edges:
        val = root(weights(root)[label])
        rows[i][j] = rows[j][i] = -val
    for i in range(n):
        d = rows[i][i]
        assert d > 0
        rows[i] = [x/d for x in rows[i]]
        for j in range(n):
            if i != j:
                rows[j] = [a-rows[j][i]*b for a, b in zip(rows[j], rows[i], strict=True)]
    return [row[n:] for row in rows]


def diagonal(i, edges, root):
    # Clearing branches of a tree uses squared weights alone.
    total = Q(1)
    for e in edges:
        a, b, label = e
        if i == a or i == b:
            total -= weights(root)[label]*diagonal(a+b-i, [f for f in edges if f != e], root)
    assert total > 0
    return 1/total


def profiles(n, labels):
    for i in range(n):
        for m in (3, 4, 5):
            yield {i: m}
    if labels != 'D4':
        for a, b in product((3, 4, 5), repeat=2):
            yield {0: a, n-1: b}


def common_energy(labels):
    edges = diagram(labels)
    n = len(edges)+1
    C, D = [gram_inverse(n, edges, root) for root in (lo, hi)]
    I = range(n)
    corr = [[hi(D[i][j]**2/(C[i][i]*C[j][j])) for j in I] for i in I]
    best = Q(1)
    count = 0
    for contacts in profiles(n, labels):
        count += 1
        # Native squared norm, including the cross term for two contacts.
        def native(root, matrix):
            result = sum(diagonal(i, edges, root)*weights(root)[m] for i, m in contacts.items())
            for i, j in combinations(contacts, 2):
                result += 2*matrix[i][j]*root(weights(root)[contacts[i]]*weights(root)[contacts[j]])
            return result
        lower, upper = native(lo, C), native(hi, D)
        if lower > 1:
            s2 = lower-1
        else:
            # A simple cycle is affine. The other equalities are exact on the diagonal.
            if len(contacts) == 2 and set(labels) == {'3'} and set(contacts.values()) == {3}:
                continue
            assert upper <= 1
            s2 = max(Q(1, 4), lower-Q(1, 2))
        heights = []
        for i in I:
            value = sum(D[i][j]*hi(weights(hi)[m]) for j, m in contacts.items())
            t2 = s2*C[i][i]/value**2
            if t2 >= 1:
                break
            heights.append(J_lower(t2))
        else:
            estimate = max(sum(heights[i] for i in group)**2 /
                           sum(corr[i][j] for i in group for j in group)
                           for k in range(1, n+1) for group in combinations(I, k))
            best = min(best, estimate)
    return count, best


def small_ranks():
    for labels in ('33', '43', '53', '333', '433', '343', '533', 'D4'):
        count, bound = common_energy(labels)
        print(labels, count, 'native profiles, common wall energy >=', int(1000*bound), '/1000')
        assert bound > (Q('.295') if len(diagram(labels)) == 2 else Q('.309'))



def cubic(poly, root):
    left, right = Q(1, 2), Q(1)
    assert poly(left) < 0 < poly(right)
    for _ in range(50):
        mid = (left+right)/2
        if poly(mid) < 0:
            left = mid
        else:
            right = mid
    return (1+(left if root is lo else right))/2


def cos2(m, root):
    if m in (3, 4, 5):
        return weights(root)[m]
    if m == 7:
        return cubic(lambda x: 8*x**3+4*x*x-4*x-1, root)
    if m == 8:
        return (2+root(2))/4
    if m == 9:
        return cubic(lambda x: 8*x**3-6*x+1, root)
    raise ValueError(m)


def gap(a, b):
    """True only when the whole interval avoids allowed absolute products."""
    return (a > 0 and b*b < Q(3, 4) and
            all(b*b < cos2(m, lo) or a*a > cos2(m, hi) for m in (3, 4, 5)))


def F(t2):
    if t2 >= 1:
        return Q(1)
    return J_lower(t2)**2


class Dihedral:
    def __init__(self, k, labels, w=Q(0)):
        self.key = (k, labels, w)
        self.k, self.w = k, w

        def data(root):
            c2 = cos2(k, root)
            c = root(c2)
            a = root(cos2(labels[0], root))
            b = root(cos2(labels[1], root)) if len(labels) == 2 else Q(0)
            values = [(a+c*b)**2/(1-c2), (b+c*a)**2/(1-c2)]
            return (a*a+2*c*a*b+b*b)/(1-c2)+w-1, values

        self.h, vl = data(lo)
        self.H, vu = data(hi)
        self.t = [self.h/z for z in vu]
        self.upper = [self.H/z for z in vl]
        assert self.h > 0 and max(self.upper) < Q(2, 3)
        self.energy = max(F(max(self.t)), sum(J_lower(x) for x in self.t)**2 /
                          (2+2*hi(cos2(k, hi))))


def low_dihedrals():
    for k, m in [(3, 7), (3, 8), (3, 9), (4, 5)]:
        yield Dihedral(k, (m,))
        yield Dihedral(m, (k,))
    yield Dihedral(3, (3, 4))
    yield Dihedral(4, (3, 3))
    for w in (Q(1, 4), Q(1, 3), Q(3, 8)):
        yield Dihedral(7, (3,), w)
    yield Dihedral(8, (3,), Q(1, 4))


def pair_checks(profiles):
    # Every low rank-two pair, including shared third components.
    for a, b in product(profiles, repeat=2):
        if a.w == Q(1, 3) and b.k == 3:
            for j in range(2):
                if a.H*b.upper[j] < a.w:
                    continue
                # Contact to b at j. Absolute product is sqrt(h_a h_b)-sqrt(w h_b/t_j^2).
                low = lo(a.h*b.h)-hi(a.w*b.H/b.t[j])
                high = hi(a.H*b.H)-lo(a.w*b.h/b.upper[j])
                assert gap(low, high), (a.key, b.key, j)
        overlap = [Q(0)]
        if a.w and a.w == b.w:
            overlap += {Q(1, 4): [Q(1, 4)], Q(1, 3): [Q(1, 3), Q(1, 6)],
                        Q(3, 8): [Q(3, 8), Q(1, 8)]}[a.w]
        for q in overlap:
            if gap(lo(a.h*b.h)-q, hi(a.H*b.H)-q):
                continue
            if any(min(i+j, 1/(u+v)) > T(4-2*lo(3))
                   for i, u in zip(a.t, a.upper) for j, v in zip(b.t, b.upper)):
                continue
            assert a.k == b.k == 8 and a.w == b.w == Q(1, 4), (a.key, b.key, q)
            assert min(a.energy, b.energy) > Q(1, 4)
    print('Two low dihedral components each require an A1 and costs more than 1/4')

def singleton_checks(profiles):
    # One rank four, one low dihedral D and three singletons.
    budget, pair = Q('.691'), Q('.424')
    p = 2-hi(3)
    assert budget-p < pair
    for d in profiles:
        k, f, u = d.k, max(d.t), max(d.upper)
        if d.w:
            # No A2 or A3 spectator. A non-target has at most one shared contact.
            if d.w == Q(1, 4):
                assert f + 1/(1+4*d.H) > T(pair)
            continue

        # S is a singleton. First bound instances where S avoids D.
        # Two such S must have identical squared heights 1/(4h_D).
        a, b = 1/(4*d.H), 1/(4*d.h)
        noncontact = f + a/(1+a) <= T(pair)
        if noncontact:
            assert f + 2*a/(1+2*a) > T(pair)
            assert f + a/(Q(3, 5)+a) > T(pair)
            # Retained cost below .4 is zero or a single simple contact to an A1.
            helper = (f + a/(Q(3, 4)+a) <= T(pair)
                      and b*T(budget-p-d.energy) >= Q(1, 4))
            assert not helper or (k == 7 and d.key[1] == (3,))
            assert gap(a, b)
            if helper:
                assert gap(a-Q(1, 4), b-Q(1, 4))
                for q in (Q(0), Q(1, 4)):
                    assert gap(a-hi(1+b-q)/2, b-lo(1+a-q)/2)
                assert lo(Q(3, 4)+a) > b  # reciprocal arrows

        # Any S meeting D by a bond has its shadow constrained by that contact.
        if k >= 6:
            continue  # no finite extension
        w = 1/(4*(1-cos2(k, lo)))
        contact_floor = F(w/(w+u*(1-w)))
        if k >= 4:
            assert d.energy+contact_floor > pair
            continue
        if noncontact:
            # At most one non-contact, so two more singleton contacts are required.
            assert F(f+a/(1+a))+2*contact_floor > budget
        if d.energy+3*contact_floor > budget:
            continue
        # Only (3;8) and (3;9) can get this far. All three S contact D.
        assert d.key[1] in ((8,), (9,))
        assert d.energy+2*contact_floor+F(w/(w+u*(1-w-Q(1, 4)))) > budget
        # A heavier contact has w >= 2/3. The bound just checked also covers it.
        assert d.energy+2*contact_floor+F(w/(w+d.upper[0]*(1-w))) > budget
        high = (lo(w/u)+Q(1, 2)/hi(d.H))**2
        assert d.energy+2*contact_floor+F(high/(high+1-w)) > budget
        assert gap(w/u-w, w/max(d.t)-w)
    print('Rank four, one low dihedral and three singletons excluded')


def classification_checks():
    # Native single-contact t_max^2, with squared old/new cosines a,b.
    def f(a, b):
        return (a+b-1)/(a*b)

    c5 = cos2(5, lo)
    assert f(Q(1, 4), (5+lo(5))/8) > Q(2, 3)
    assert f(Q(1, 2), Q(3, 4)) == Q(2, 3)
    assert f(c5, c5) > Q(2, 3)
    assert Q(1, 4)/(1-cos2(5, hi)) < Q(3, 4)
    assert Q(1, 2)/(1-c5)-1+Q(1, 4) > Q(1, 2)
    assert Q(1, 4)/(1-cos2(9, lo))-1+Q(1, 4) > 1
    assert Q(1, 4)/(1-cos2(7, lo))-1+Q(2, 5) > 2*(Q(3, 4)-Q(2, 5))
    assert Q(1, 4)/(1-cos2(8, lo))-1+Q(1, 3) > 2*(Q(3, 4)-Q(1, 3))
    # Two native contacts require h<2(1-max(a,b)-w).
    def h(k, a, b):
        c = cos2(k, lo)
        return (a+b+2*lo(c*a*b))/(1-c)-1
    for k, a, b in [(3, Q(1, 4), c5), (3, Q(1, 2), Q(1, 2)),
                    (4, Q(1, 4), Q(1, 2)), (5, Q(1, 4), Q(1, 4))]:
        assert h(k, a, b) >= 2*(1-max(a, b))
    assert h(3, Q(1, 4), Q(1, 2))+Q(1, 4) > Q(1, 2)
    s = h(4, Q(1, 4), Q(1, 4))+Q(1, 4)
    assert 2*F(s/(s+Q(1, 2)))/(1+hi(Q(1, 2))) > 2-lo(3)
    p, g = 2-hi(3), lo(3)-hi(2)
    assert 2*Q('.295')+Q('.424') > 1
    assert Q('.309')+p+Q('.424') > 1
    assert Q('.295')+p+g+p/2 > 1
    print('Dihedral truncation and final component sums OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertion checking is required')
    small_ranks()
    classification_checks()
    profiles_to_test = list(low_dihedrals())
    pair_checks(profiles_to_test)
    singleton_checks(profiles_to_test)
