"""An additional side between two disjoint projected H4 walls."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from compact_interval import I,bond
from check_compact_projection import hi,lo
from check_compact_common_walls import F

zero,one = Q(0),Q(1)
half = Q(1,2)


def weights(last=9):
    return [I(0)]+[bond(m) for m in range(3,last+1)]+[I(bond(last+1).l,1)]


def contacts():
    # One retained contact at most on each remaining A3.
    # The inverse diagonal is 3/2, 2, 3/2.
    yield I(0),I(0),I(0)
    for j in range(1,4):
        for m in (3,4,5):
            beta = bond(m)
            q = beta**2*Q(j*(4-j),2)
            if q.l<1:
                yield q,bond(5)*Q(4-j,2)*beta,beta*Q(j,4)


def terminal(A,B,S,goal):
    assert A.key[:2]==B.key[:2]==('H4',((3,3),))
    assert not A.external.u and not B.external.u and not S.q.u
    f = A.f[0]
    h = A.h.root()
    R = A.C[0][0].root()
    u = Q(5,8)
    Y = (A.h+u).root()
    assert Y.overlap(A.v[0]/R)
    assert 2*f.l>1
    # At the far endpoint of the first side the other original opposite
    # is disjoint. The next wall must have strictly positive projection
    # in the second released direction. Use the common energy bound.
    fs = S.info()[0]
    e = min(goal-F(fs.l),2*(goal-Q('.448')))
    C = (1+e)/(1-e)
    counts = Counter()
    survivors = []
    # At the vertex on d and c1, c1 retains a bond of label three
    # at the terminal A3 node, so g^2 < 5/8.
    for (w1,r1,o1),(w2,r2,o2),bs,g in product(contacts(),contacts(),weights(),
                                                  (I(0),bond(3),bond(4))):
        q = w1+w2+bs**2
        k = g+o1
        det = u*(1-q)-k**2
        if det.u<=0:
            continue
        counts['spherical'] += 1
        # The unscaled wall height is less than C by the joint vertex bound.
        def test(b,depth):
            x = (b+r1)*R
            s = (x*Y+k)/h
            if not s.u or s.l>=C:
                return
            if (A.h*(1-q)+u*s**2+2*h*s*k).l>=(C*C-1)*det.u:
                return
            y2 = 1-q+s**2-x**2
            if y2.u<=0:
                return
            y = I(lo(max(0,y2.l)),hi(y2.u))
            b2 = y/R-r2
            if not b2.allowed():
                return
            g2 = s*h-y*Y-o2
            if not g2.allowed():
                return
            if not (s*S.a.root()-bs*(1+S.a).root()).allowed(positive=not bs.u):
                return
            if b.width()>Q(1,10**6) and depth<22:
                for z in b.bisect():
                    test(z,depth+1)
                return
            survivors.append((w1,w2,bs,g,b,b2,g2,s))
        for b in weights()+[I(1,max(one,C/R.l))]:
            test(b,0)
    print('terminal',dict(counts),'surviving',len(survivors),survivors[:3],flush=True)
    return not survivors
