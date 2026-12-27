"""Additional comparisons from projections onto Coxeter faces.

A spherical connected diagram with a multiple edge has no component
of type A or D5. We use the centre distance to each such face. The
global lower bounds on compact radii are supplied in the proof.
"""
from functools import lru_cache
from fractions import Fraction as Q
from compact_wall import Local,I,O,Z,lo,hi,S,bits,angle
from compact_energy_split import Oriented
from compact_face_budget import Heavy,HeavyRefine
from compact_contact_strips import Contract


def radius(n):
    if n>=9:
        return Q(17,20)
    return {7:Q('.607'),8:Q('.6975')}.get(n,Z)


class Nested:
    def faces(self,k):
        """Subtrees on the new wall and at most three old ones.

        A new finite contact and the old adjacent nodes are tested
        with their full old Gram. Only the exact sign at the actual
        contact matters when the interval reaches one.
        """
        K = {i:m for i,m in k.retained}
        if k.label:
            K[k.i] = k.label
        P = {1<<i for i,m in K.items() if m!=-1}
        for size in range(1,min(3,self.n-8)+1):
            following = set()
            for A in sorted(P):
                if k.label==-1 and A>>k.i&1:
                    continue
                idx = list(bits(A))
                links = [(i,K[i]) for i in idx if i in K]
                heavy = any(abs(m)>=4 for i,m in links)
                heavy |= any(m>=4 and j in idx for i in idx for j,m in self.tree[i])
                if size<3:
                    for i in idx:
                        for j,m in self.tree[i]:
                            if j not in idx:
                                following.add(A|1<<j)
                    for j in K:
                        if j not in idx:
                            following.add(A|1<<j)
                if not heavy:
                    continue
                if any(all(i not in part for i,m in links) for part in self.parts(A)):
                    continue
                # A native spherical deletion (including its subsets) suffices.
                # Alternatively discard whenever a minimal bad set is contained.
                if any(A&mask==mask for mask in k.bad):
                    continue
                C = self.inverse(A)
                y = tuple(sum((angle(m)*C[i][j] for i,m in links),I(0)) for j in self.old)
                c = sum((angle(m)*y[i] for i,m in links),I(0))
                if c.l>=1:
                    continue
                assert radius(self.n-size-1)>0 and size+1<=4
                loss = hi(max(Z,self.chamber-radius(self.n-size-1))*(1-c.l))
                yield y,loss
            P = following

    @lru_cache(None)
    def groups_for(self,k):
        return tuple(self.faces(k))

    def make(self,cell,mode=1):
        w = super().make(cell,mode)
        if not w:
            return
        z = I(cell.z0,cell.z1)
        shift = hi(self.elsewhere*w.outside.u)
        out = []
        if self.mark:
            out.append(self.row(w.native,w.height.l-shift-z.u*Q(11,20)))
            out.extend(self.row(tuple(-O if j==i else Z for j in self.old),-Q(11,20))
                       for i in self.old)
        for y,u in self.groups_for(cell.kind):
            V = tuple(a-z*b for a,b in zip(w.native,y))
            rhs = w.height.l-shift-z.u*u
            if rhs>0:
                out.append(self.row(V,rhs))
        w.rows += tuple(out)
        return w


class SplitFace(Nested,Oriented):
    pass


class Full(Nested,Local):
    pass


class WholeFace(Nested,Heavy):
    pass


class TwoFaces(Contract,HeavyRefine):
    pass
