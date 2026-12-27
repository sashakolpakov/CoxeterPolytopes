"""Distance to a Coxeter face and the transverse edge at its farthest point."""
from fractions import Fraction as Q
from functools import lru_cache
from compact_wall import Z,O,I,hi,lo,angle,bits
from compact_nested_faces import (SplitFace,WholeFace,Full,Nested,TwoFaces,radius)


@lru_cache(None)
def exit_floor(rank,edges):
    if rank==4 and edges==(3,3,5):
        # Diagonal at the narrow end and a simple contact there.
        w = (3+lo(5))/8
        return 1-Q(5,8)/(Q(1,4)*(1-w-Q(1,4))/(Q(1,2)-Q(3,4)*w)-Q(3,8))
    if rank!=2 or edges[0]<6:
        return Z
    if edges[0]==6:
        return Q(1,2)
    return max(Z,1-4*(1-angle(edges[0]).l**2))


@lru_cache(None)
def bound(b,E,f):
    # Return an upper bound on the norm squared of the defining-wall
    # component of the original centre vector, in F(p)=1 units.
    t = max(Z,E-b)
    if f<=1-b:
        return t
    for _ in range(9):
        h = hi(1-f)+hi(f*t)
        t = min(t,max(Z,(1-b)*h*h+E-1))
    return t


def floors(n,deep):
    return deep if n>=9 else radius(n) if n>=7 else Q('.448') if n>=5 else Z


class Exit:
    """Add the remaining face tests to Nested's original one-wall bounds."""
    @lru_cache(None)
    def groups_for(self,k):
        out = list(super().groups_for(k))
        K = dict(k.retained)
        if k.label:
            K[k.i] = k.label
        for size in range(1,4):
            n = self.n-size-1
            b = floors(n,self.deep)
            if not b:
                continue
            high = b>radius(n)
            if size==2 and not high:
                continue
            if not high and size==1 and not any(abs(h)>=6 for h in K.values()):
                continue
            if not high and size==3 and 5 not in K.values() and not any(m==5 for i,j,m in self.edges):
                continue
            for A in self.subsets(tuple(sorted(K.items())),size):
                if any(A&bad==bad for bad in k.bad):
                    continue
                idx = tuple(bits(A))
                links = [(i,K[i]) for i in idx if i in K]
                labels = [abs(m) for i,m in links]
                labels.extend(m for i,j,m in self.edges if i in idx and j in idx)
                if len(labels)!=size or max(labels)<4:
                    continue
                if any(not any(i in part for i,m in links) for part in self.parts(A)):
                    continue
                f = exit_floor(size+1,tuple(sorted(labels)))
                budget = bound(b,self.chamber,f)
                if budget>=max(Z,self.chamber-radius(n)):
                    continue
                C = self.inverse(A)
                y = tuple(sum((angle(m)*C[i][j] for i,m in links),I(0)) for j in self.old)
                c = sum((angle(m)*y[i] for i,m in links),I(0))
                if c.l<1:
                    out.append((y,hi(budget*(1-c.l))))
        return tuple(out)

    @lru_cache(None)
    def subsets(self,signature,size):
        # Connected subsets with the new node included. Dotted bonds
        # cannot survive so prefilter them.
        sites = {i for i,m in signature if m!=-1}
        forbidden = {i for i,m in signature if m==-1}
        reach = {1<<i for i in sites}
        for _ in range(1,size):
            next_reach = set()
            for a in reach:
                near = sites|{i for j in bits(a) for i,m in self.tree[j]}
                next_reach.update(a|(1<<i) for i in near-forbidden if not a>>i&1)
            reach = next_reach
        return tuple(sorted(reach))


class EndSplit(Exit,SplitFace):
    pass


class EndAll(Exit,Full):
    pass


class EndConnected(Exit,WholeFace):
    pass
