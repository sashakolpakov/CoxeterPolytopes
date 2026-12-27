"""Interactions between a shared wall and walls in orthogonal components."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from check_compact_component import diagrams,S,weight,gram_inverse,lo,hi
from check_compact_light import shells,ties
from check_compact_three_small import H,T
from check_compact_common_walls import F,J_lower
from check_compact_dihedral_pair import pair
from compact_interval import I,bond,tangent

zero = Q(0)
one = Q(1)
half = Q(1,2)
quarter = Q(1,4)
p = 2-hi(3)
g = lo(3)-hi(2)


class Anchor:
    """Data of a wall supported in one component and closing >= 2 axes."""
    def __init__(self,d,w,price):
        self.r,self.kind = d.r,d.kind
        J,_,matches,(ql,qu),h,H,_ = w
        self.key = str(d.kind)+str(d.r),matches,ql
        self.price = price
        self.h = I(h,H)
        self.external = I(ql,qu)
        self.C = [[I(d.L[i][j],d.U[i][j]) for j in d.I] for i in d.I]
        self.J = J
        self.v = [sum(self.C[i][j]*bond(l) for i,l in matches) for j in d.I]
        self.f = [self.h*self.C[i][i]/self.v[i]**2 for i in d.I]
        assert all(self.f[i].u<1 for i in J)
        self.tag = tuple(i for i,t in enumerate(self.f) if t.u<1)
        assert self.tag==J

    def contact(self,i,m):
        if m:
            t = bond(m)
            return t**2*self.C[i][i],t*self.v[i]
        return I(0),I(0)

    def cross(self,second,i,m,j,n):
        if not m or not n:
            return I(0)
        return bond(m)*bond(n)*self.C[i][j]

    def contacts(self,maximum):
        yield None,0
        for i in range(self.r):
            for m in (3,4,5):
                if (bond(m)**2*self.C[i][i]).l<maximum:
                    yield i,m


@lru_cache(None)
def all_anchors(r,cap=Q('.414214')):
    ans = {}
    for kind,edges in diagrams(r):
        d = shells(r,kind,edges,cap)
        for walls,lower in ties(d):
            z = min(walls,key=lambda t:(t[3][1],t[4]))
            anchor = Anchor(d,z,Q(lower,S))
            old = ans.get(anchor.key)
            if old is None or old.price>anchor.price:
                ans[anchor.key] = anchor
    return tuple(ans.values())


def gap_ranges(base,h,positive,ceiling):
    """Cover A such that sqrt(A h)-base is a possible absolute product."""
    if not positive:
        a = base**2/h
        if a.l<=ceiling:
            yield a
    for m in range(3,12):
        a = (base+bond(m))**2/h
        if a.l>ceiling:
            return
        yield a
    l = ((base+bond(12))**2/h).l
    if l<=ceiling:
        yield I(l,ceiling)


def unlinked(anchor,f):
    return max(pair(anchor.f[i].l,f.l,anchor.f[i].u,f.u) for i in anchor.J)

def small_singletons(D,total):
    # Two singleton energies add up to <=.288.
    assert not D.external.u
    cap = Q('.288')
    assert total<=D.price+cap
    assert 3*H(cap/2)*cap<1
    stop = Q('.17')
    for k in range(170,288):
        assert 3*H(cap-Q(k,1000))*T(Q(k+1,1000))<1
    assert Q(2,5)*F(Q(2,3)/H(stop))>Q(3,5)*stop
    assert Q(91,100)/Q(127,100)>T(cap)
    # Each case has one free variable, the squared tangent of the second.
    def valid(y,directed,i,w,offset):
        if directed:
            x = 1/(1+3*y)
        else:
            x = (1-y)/(1+3*y)
        if x.l>T(cap):
            return False
        a = (quarter/y if directed else quarter*(1-y)/y)
        c = (1-w)*y/(1-y)
        if not (D.h*a).root().allowed(positive=True):
            return False
        if not ((D.h*c).root()-offset).allowed(positive=not offset.l):
            return False
        if i is not None and c.u*min(D.f[i].u,one)<w.l:
            return False
        v = max(p,F(x.l)+F(y.l))
        if not directed:
            v = max(v,F(x.l+y.l))
        if v+D.price>total:
            return False
        if unlinked(D,x)+F(y.l)>total:
            return False
        if i is None and unlinked(D,y)+F(x.l)>total:
            return False
        return True
    def split(y,directed,i,w,offset,depth):
        if not valid(y,directed,i,w,offset):
            return 1
        if depth>=24:
            raise ArithmeticError('small',D.key,directed,i,w,y)
        return sum(split(z,directed,i,w,offset,depth+1) for z in y.bisect())
    count = split(I(Q('.09'),Q(1,3)),False,None,I(0),I(0),0)
    count += split(I(Q('.09'),T(stop)),True,None,I(0),I(0),0)
    count += split(I(Q('.09'),T(stop)),True,None,I(Q(3,8)),I(0),0)
    for i,m in D.contacts(Q(2,5)):
        if m:
            w,offset = D.contact(i,m)
            count += split(I(Q('.09'),T(stop)),True,i,w,offset,0)
    return count


def two_singletons_high():
    # One of the large components has energy at least .414.
    for r in (3,4):
        for D in all_anchors(r):
            if D.price+p>=Q('.586'):
                continue
            if D.external.u:
                print('small foreign',D.key,flush=True)
                continue
            print('small',D.key,small_singletons(D,Q('.586')),flush=True)

def match(A,B,cap):
    # No external support on the chosen tied walls.
    assert A.external.u==B.external.u==0
    g = (A.h*B.h).root()
    if not g.allowed(positive=True):
        return False
    cost = max(A.price+B.price,max(unlinked(A,B.f[j]) for j in B.J))
    if cost>cap:
        return False
    return cost


def anchored_pairs():
    for i,j in ((3,3),(3,4),(4,4)):
        a,b = all_anchors(i),all_anchors(j)
        print(i,j,'counts',len(a),len(b),flush=True)
        for k,A in enumerate(a):
            for B in (b[k:] if i==j else b):
                if A.external.u or B.external.u:
                    print('foreign',A.key,B.key,flush=True)
                    continue
                m = match(A,B,1-p)
                if m:
                    print('pairs',A.key,B.key,int(m*100000),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions disabled')
    anchored_pairs()
    two_singletons_high()
