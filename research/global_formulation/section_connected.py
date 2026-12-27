"""Connected finite charts for the Part III height, after verify_sources(work).

Input files are read only.  No solver, archived multipliers or cut margins
enter the chart coefficients.  See section_connected.md for the local premises.
"""
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import isqrt


S = 10**12


def _root(a, b=1):
    """Floor of S sqrt(a/b)."""
    assert a >= 0 and b > 0
    return isqrt(S*S*a//b)


def _half_angle(a, b):
    assert 0 <= a <= b and b > 0
    t = _root(a, b)
    return S*t//(S + isqrt(S*S - t*t) + 1)


def _chain_geometry(n):
    """Rebuild the discounts and possible coexistences from chain_ref.py."""
    N = n+1
    vertices = range(n)
    edges = range(1, n-2)
    contacts = (S, _root(2), (S+_root(5))//2, _root(3))
    C = [[2*(min(i,j)+1)*(n-max(i,j)) for j in vertices] for i in vertices]
    D = [C[i][i] for i in vertices]
    K = {i: _root(C[i][i+1]**2, D[i]*D[i+1]) for i in edges}
    fallback = {i: (S+k)*(S+k-_root(2*(S-k), S)-1)//(4*(k+1))
                for i,k in K.items()}
    H = 4*N*S*S
    walls = {}
    for size in (1, 2, 3):
        for positions in combinations(vertices, size):
            # A lower Schur cost using the least possible contact at each site.
            residual = [sum(D[i]*C[k][l]-C[i][k]*C[i][l]
                            for k in positions for l in positions) - 4*N*D[i]
                        for i in vertices]
            eligible = [i for i in edges if max(residual[i:i+2]) <= 0
                        and min(residual[i:i+2]) < 0]
            if not eligible:
                continue
            for labels in product(contacts, repeat=size):
                w = tuple(zip(positions, labels, strict=True))
                h = sum(C[k][l]*b*c for k,b in w for l,c in w)-H
                u = sum(C[k][l]*(b+1)*(c+1) for k,b in w for l,c in w)-H
                if u <= 0 or (h == 0 and all(b == S for b in labels)):
                    continue
                h = max(0, h)
                lo = [sum(C[i][k]*b for k,b in w) for i in vertices]
                hi = [lo[i]+sum(C[i][k] for k in positions) for i in vertices]
                pairs = [i for i in eligible if all(hi[j]**2 >= h*D[j]
                                                     for j in (i, i+1))]
                if not pairs:
                    continue
                floors = []
                for i in vertices:
                    values = [S]
                    if hi[i]**2 >= h*D[i]:
                        values.append(_half_angle(h*D[i], hi[i]**2))
                        if lo[i]**2 <= u*D[i]:
                            values.append(S-_root(N,D[i])-1)
                    if lo[i]**2 <= u*D[i]:
                        values.extend((_half_angle(lo[i]**2, u*D[i]),
                                       S-_root(u,H)-1+_root(lo[i]**2,H*D[i])))
                    floors.append(max(0, min(values)))
                discount = {}
                for i in pairs:
                    a,b = floors[i:i+2]
                    q = max(a+b, (S+K[i])*max(a,b)//S)//2
                    if q < fallback[i]:
                        discount[i] = q
                if discount:
                    walls[w] = (h, u, discount, floors)

    def compatible(w, z):
        h,u = walls[w][:2]
        g,v = walls[z][:2]
        lower = isqrt(h*g)-sum(C[i][j]*(b+1)*(c+1) for i,b in w for j,c in z)
        upper = isqrt(u*v)+1-sum(C[i][j]*b*c for i,b in w for j,c in z)
        return (10*upper >= 9*H or lower <= 0 <= upper or
                any(2*S*lower <= (a+1)*H and 2*S*upper >= a*H for a in contacts))

    return walls, fallback, compatible


def _chain_gram(n):
    # Round only the positive scalar multiplying each centered prefix.
    # Its true projection is nonnegative, so increasing the scalar is safe.
    N = n+1
    scale = [Q(_root(1, N*r*(N-r))+1, S) for r in range(1, N)]
    base = [[N*(min(i,j)+1)*(n-max(i,j))*scale[i]*scale[j]
             for j in range(n)] for i in range(n)]
    rows = [(i,i) for i in range(n)] + [(i,i+1) for i in range(1,n-2)]
    return [[(base[i][k]+base[i][l]+base[j][k]+base[j][l])/4
             for k,l in rows] for i,j in rows]


def _chain_charts(n, layers):
    walls, fallback, compatible = _chain_geometry(n)
    gram = _chain_gram(n)
    for stage, layer in enumerate(layers, 1):
        # Only wall identifiers are read.  The partition may be arbitrary:
        # take the first layer containing an actual wall, else the null case.
        assert layer
        last = stage == len(layers)
        if last:
            assert len(layer) == 1 and layer[0][0] is None
            labels = [None]
        else:
            labels = [tuple(tuple(pair) for pair in record[0]) for record in layer]
            assert len(set(labels)) == len(labels) and all(w in walls for w in labels)
        for index, w in enumerate(labels, 1):
            prices = fallback.copy()
            for z, (_, _, discounts, _) in walls.items():
                if w is not None and w != z and not compatible(w,z):
                    continue
                for i,q in discounts.items():
                    prices[i] = min(prices[i], q)
            singles = walls[w][3] if w is not None else [0]*n
            b = [Q(v,S) for v in singles + list(prices.values())]
            assert len(gram) == len(b)
            yield dict(name=f'A{n}.stage{stage}.{index}', n=n, kind='finite',
                       G=gram, b=b, budget=Q(1))
        if not last:
            for w in labels:
                del walls[w]


def _dot(a, b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def _fork_walls():
    # T24 ends in -1.  A negative prefix index denotes half that vector.
    def prefix(k,j):
        value = -1 if abs(k) == 24 and j == 25 else int(j <= abs(k))
        return Q(value, 2 if k < 0 else 1)

    walls = {i: (Q(0), [Q(int(j == i+1)-int(j == i)) for j in range(1,26)])
             for i in range(1,25)}
    walls[25] = Q(0), [Q(-int(j >= 24)) for j in range(1,26)]
    extra = [(1,3), (3,11), (4,1,15), (4,18), ('5/2',1,-25),
             (6,6,20), ('9/2',8,-24), ('11/2',13,-24), (6,7,17),
             ('15/2',5,16,-24), (8,2,12,20), (7,10,21), (7,1,9,19)]
    for i,(time,*parts) in enumerate(extra,26):
        walls[i] = Q(time), [sum(prefix(k,j) for k in parts) for j in range(1,26)]
    for i,(t,d) in walls.items():
        for j,(u,e) in walls.items():
            assert _dot(d,e)-t*u in ((2,) if i == j else (-1,0))
    return walls


def _fork_point(walls, drop, add):
    roots = set(range(1,26))
    assert len(drop) == len(set(drop)) == len(add) == len(set(add)) > 0
    assert set(drop) <= roots and set(add) <= walls.keys()-roots
    active = (roots-set(drop)) | set(add)
    mat = [walls[i][1]+[walls[i][0]] for i in sorted(active)]
    for j in range(25):
        k = next(k for k in range(j,25) if mat[k][j])
        mat[k],mat[j] = mat[j],mat[k]
        mat[j] = [x/mat[j][j] for x in mat[j]]
        for i in range(25):
            if i != j and (c := mat[i][j]):
                mat[i] = [x-c*y for x,y in zip(mat[i],mat[j],strict=True)]
    point = [row[-1] for row in mat]
    assert all(_dot(point,d) <= t for t,d in walls.values())
    assert all(_dot(point,walls[i][1]) == walls[i][0] for i in active)
    return point


def _fork_chart(data):
    walls = _fork_walls()
    points = [_fork_point(walls, drop, add) for drop,add in data[9]]
    assert len(points) == len(set(map(tuple,points))) == 25
    gram = [[_dot(w,v) for v in points] for w in points]
    b = []
    for i in range(25):
        residual = 1-gram[i][i]
        assert residual > 0
        root = Q(isqrt(residual.numerator), isqrt(residual.denominator))
        assert root*root == residual
        b.append(1-root)
    return dict(name='D25.cone', n=25, kind='finite', G=gram, b=b, budget=Q(1))


def charts(work):
    """Emit all connected chain charts and the common D25 fork chart."""
    if not __debug__:
        raise RuntimeError("Chart construction requires assertions")
    layers = json.loads((work/'second'/'chain_ref.json').read_bytes())
    for n in range(22,26):
        yield from _chain_charts(n, layers[str(n)])
    yield _fork_chart(json.loads((work/'partIII'/'cone25.json').read_bytes()))
