"""Simultaneous Gram tests on two new walls with one or two old ones.

All nonnegative projection weights are tested on the original farthest
vector. Only forced spherical faces are used for the distance bounds.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from compact_wall import I,O,Z,S,hi,angle,low,up
from compact_face_exit import exit_floor, bound, floors
from compact_corner_products import positive_solve
from compact_simple_support import SphericalPairs
from compact_nested_faces import TwoFaces


@lru_cache(None)
def directions(n,edges):
    """Rows indexed by the two new walls, then by retained old walls."""
    assert n in (3,4)
    labels = tuple(sorted(m for i,j,m in edges))
    if len(edges)!=n-1 or labels[-1]<4 or labels[-1]>5:
        return ()
    # A connected spherical diagram here has just one multiple edge.
    if labels[-2]!=3:
        return ()
    seen = {0}
    for _ in range(n):
        for i,j,h in edges:
            if i in seen or j in seen:
                seen.update((i,j))
    if len(seen)!=n:
        return ()
    U = [[Q(i==j) for j in range(n)] for i in range(n)]
    L = [a[:] for a in U]
    for i,j,m in edges:
        U[i][j] = U[j][i] = -angle(m).l
        L[i][j] = L[j][i] = -angle(m).u
    if positive_solve(L,[O]*n) is None:
        return ()
    ans = []
    for a,b in ((O,Z),(Z,O),(O,O)):
        q = positive_solve(U,[a,b]+[Z]*(n-2))
        norm2 = a*q[0]+b*q[1]
        assert norm2==sum(q[i]*q[j]*U[i][j] for i in range(n) for j in range(n))
        ans.append((q,norm2,exit_floor(n,labels)))
    return tuple(ans)


def exact_label(l,h):
    if h is None or h>=S*86//100:
        return
    valid = [m for m in (0,3,4,5) if up(angle(m).u)>=l and low(angle(m).l)<=h]
    if len(valid)==1:
        return valid[0]


class Added:
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.heavy_rows = [0,0,0]

    @lru_cache(16000)
    def geometry(self,A,B,m):
        D = self.D
        eligible = set(i for i,k in A+B if 3<=k<=5)
        old = {(min(i,j),max(i,j)):k for i,j,k in D.edges}
        choices = {(i,) for i in eligible}
        choices.update(combinations(sorted(eligible),2))
        choices.update((i,j) for i,j in old if i in eligible or j in eligible)
        rows = []
        for g in sorted(choices):
            if len(g)>D.maxextra:
                continue
            ids = {i:2+k for k,i in enumerate(g)}
            edges = [(0,1,m)] if m else []
            links = [(k,ids[i],v) for k,wall in enumerate((A,B)) for i,v in wall if i in ids]
            if any(v<3 or v>5 for _,_,v in links):
                continue
            edges += links
            if g in old:
                edges.append((2,3,old[g]))
            for q,N,exitprice in directions(len(g)+2,tuple(edges)):
                b = floors(D.n-2-len(g),D.deep)
                loss = hi(N*bound(b,D.chamber,exitprice))
                rows.append((q[0],q[1],tuple(zip(g,q[2:],strict=True)),loss))
        return tuple(rows)

    @lru_cache(12000)
    def unscaled(self,w):
        a = w.wall
        z = I(a.cell.z0,a.cell.z1)
        return a.height.l/z.u,tuple((v/z).u for v in a.native)

    @lru_cache(32000)
    def joint(self,u,v):
        ans = super().joint(u,v)
        if not ans or self.overlap(u,v) or u.Q or v.Q or not u.z or not v.z:
            return ans
        pair = self.polygon.interval(u,v)
        if not pair:
            return ans
        m = exact_label(*pair)
        if m is None:
            return ans
        self.heavy_rows[0] += 1
        data = self.geometry(u.sig,v.sig,m)
        if not data:
            return ans
        self.heavy_rows[1] += 1
        e,U = self.unscaled(u)
        f,V = self.unscaled(v)
        out = []
        for a,b,old,y in data:
            rhs = a*e+b*f-y
            if rhs>0:
                w = [a*x+b*t for x,t in zip(U,V,strict=True)]
                for i,p in old:
                    w[i] -= p
                out.append(self.D.row(w,rhs))
        self.heavy_rows[2] += len(out)
        return ans+tuple(out)


class JointHeavy(Added,TwoFaces):
    pass


class JointSimple(Added,SphericalPairs):
    pass


def regression():
    # H3, B3, H4, F4, one nonspherical path, and an ambiguous band.
    for n,L in ((3,(5,3)),(3,(4,3)),(4,(3,3,5)),(4,(3,4,3))):
        edges = tuple((i,i+1,m) for i,m in enumerate(L))
        rows = directions(n,edges)
        assert len(rows)==3
        assert all(q[0]>0 and q[1]>0 and v>1 for q,v,h in rows)
    assert not directions(4,((0,1,3),(1,2,5),(2,3,3)))
    assert exact_label(0,S//2) is None and exact_label(S//2,S//2)==3
    assert exact_label(S*85//100,None) is None
