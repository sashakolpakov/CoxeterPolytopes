"""Uniform height bands and orthogonal polygon constraints at a singleton."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from compact_singleton_axis import Single,short,intersect,bands
from compact_wall import S,I,Local,nnroot,angle,Z,O,up,low,lo,hi,J_lower,T


@lru_cache(65536)
def orthogonal(v,tip,corner):
    # Angles at p and its two neighbours combined cost at least
    # 3 atan(sqrt(1-X^2-v^2)/(v X)). The fourth corner is replaced
    # by two lower bounds, covering intersection and disjoint cases.
    assert 0<v<=S and 0<=corner<=S and 0<=tip<=S
    vertical = corner+corner**3//(6*S*S)
    K = isqrt((S+tip)*S*S//(S-tip)) if tip<S else 0
    def over(x):
        if x*x+v*v>=S*S:
            return False
        z = isqrt(S*S-x*x-v*v)
        # The replacement for a quadrilateral tip may be cheaper
        # than two ordinary corners, or it may be more costly.
        def branch(factors):
            a,b = 1,0
            negative = False
            for d,w in factors:
                a,b = d*a-w*b,d*b+w*a
                if b<0:
                    negative = True
                elif negative and b>0:
                    return True
            return False
        common = [(v*x,z*S)]*3
        if vertical:
            common.append((S*S,vertical*z))
        if not branch(common+[(S,z)]*4):
            return False
        return tip==S or branch(common+[(S*S,z*K)]*2)
    a,b = 0,S
    while a+10<b:
        m = (a+b)//2
        if over(m):
            a = m
        else:
            b = m
    return Q(a,S)


class Vertical(Single):
    def __init__(self,name,energy,last,a,b,tlo=Z,thi=O):
        assert 0<=a<b and a*a<short
        L = max(a,tlo)
        U = min(thi,hi(T(min(b*b,short))))
        super().__init__(name,energy,last,L,U,a,b)

    def make(self,cell,mode=1):
        w = super().make(cell,mode)
        if not w:
            return
        i = cell.kind.i
        q = self.retained(i,cell.kind.retained)[2]
        D = hi(1-q.l)
        B = I(*cell.foreign).root()
        tip = max(0,(w.height.l*self.t.l/cell.z1-B.u)/self.root.u)
        if tip>0 or not B.u:
            # Take the next possible contact, including the unbounded tail.
            k = next((g.l for g in bands()[1:] if g.u>=tip),O)
            tip = max(tip,k)
        angle0 = min(S,low(B.l/D))
        tip0 = min(S,low(tip/D))
        # Round downward for shared cache entries. The value S forces
        # disjointness since compactness excludes parallel projections.
        step = S//200
        l = orthogonal(up(self.v.u),tip0//step*step,angle0//step*step)
        if l*l>=self.E:
            return
        if l>w.low[i]:
            v = list(w.low)
            v[i] = l
            w.low = tuple(v)
            w.rows += (self.row(self.axes[i],l),)
        return w
