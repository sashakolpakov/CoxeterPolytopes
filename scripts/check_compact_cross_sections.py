"""One triangle and arbitrary retained old normals at the new vertex."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import os,gc
from check_compact_triangle_plane import (Plane,Joint,files as parent,common,write_trace,Strip,
    clear,LocalRefine,ContractedFaces,active,light,regression,combinations,triangle_cases,
    I,Z,O,S,low,up,lo,hi)


class Section(Plane):
    def __init__(self,*args):
        super().__init__(*args)
        self.b = Q('.607') if self.n==9 else Q('.6975')
        self.half = Q(1,2)

    def make(self,cell,mode=1):
        W = super().make(cell,mode)
        if not W:
            return
        z = I(cell.z0,cell.z1)
        B = I(*cell.foreign).root()
        s = W.height
        H = self.wall_height
        # Apply the face comparison to every actual old heavy pair.
        for j,m in cell.kind.retained+((cell.kind.i,cell.kind.label),):
            if abs(m)<4:
                continue
            a = next(b for k,b in W.beta if k==j)
            h = hi(max(Z,(1-self.b)*(z.u*z.u-a.l*a.l)))
            v = list(W.native)
            v[j] -= a
            W.rows += (self.row(v,s.l-z.u*B.u*max(self.maximum)-h),)
        if B.u:
            return W
        # Every projected wall here is pure on the large component.
        # At a simple old subset take one ray through the projected
        # wall at either of the other small vertices.
        masks = {0}
        for mask in cell.kind.bad:
            for j in self.old:
                if mask&(1<<j):
                    masks.add(mask^(1<<j))
        masks.update(1<<j for j,a in W.beta)
        masks.update(self.maximal(cell.kind.bad))
        for m in sorted(masks):
            if m==self.chain[cell.kind.i]:
                continue
            A = self.inverse(m)
            bet = [(j,a) for j,a in W.beta if m&(1<<j)]
            if m and not bet:
                continue
            G = tuple(sum((a*A[j][k] for j,a in bet),I(0)) for k in self.old)
            V = tuple(v-g for v,g in zip(W.native,G))
            h = z**2-sum((a*G[j] for j,a in bet),I(0))
            M = W.h+h
            if M.l<=0 or not s.l:
                continue
            for k,t in enumerate(self.t):
                f = self.f[k]
                u = min(s.l/M.u,(1-f.u)/s.u)
                cost = 1-hi(max(Z,1-u*u*M.l-f.l))
                if cost<=t.l*self.maximum[k]:
                    continue
                a = tuple(up(u*v.u) for v in V)
                b = tuple(up(t.l*w.u) for w in self.axis[k])
                W.rows += (Joint(a+b,low(cost),(a,low(cost-t.l*self.maximum[k]))),)
        # The two unit normals have product magnitude g/z.
        # Clear the triangle wall from W. Use the face bound for
        # heavy finite angles, and the timelike point for dotted.
        g = H*s
        h = z**2-g**2
        b = self.b if 2*g.l>z.u else Z
        loss = hi(max(Z,-h.l,(1-b)*h.u))
        # F(c)=H-sum(a_j X_j), a_j nonnegative. Use the
        # basis in the dual cone specified by the contact labels.
        x = [I(0),I(0)]
        from compact_wall import angle
        for j,m in enumerate(self.side.key[1]):
            x[j] = angle(m)/(1-self.kappa**2).root()
        coeff = tuple(up((g*sum((x[j]*self.axis[j][k] for j in range(2)),I(0))).u)
                      for k in range(2))
        rhs = s.l+g.l*H.l-loss
        maxside = min(H.u,hi(self.upper*(1+H.u**2)))
        a = tuple(up(v.u) for v in W.native)
        W.rows += (Joint(a+coeff,low(rhs),(a,low(rhs-g.u*maxside))),)
        return W


def files():
    return {**parent(),Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()}


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use single watchdog with assertions')
    p = common()
    p.add_argument('--indices',type=int,nargs='+')
    p.add_argument('--slices',type=int,default=1)
    p.add_argument('--strips',type=int,default=2)
    a = p.parse_args()
    assert a.energy==1 and a.slices>0 and a.split>0
    before = files()
    print('bindings',before,flush=True)
    regression()
    emit = write_trace(a.trace)
    for name in a.types:
        assert int(name[1:]) in (7,8)
        for i,d in enumerate(triangle_cases()):
            if a.indices and i not in a.indices:
                continue
            step = (Q('.2679')-d.energy)/a.slices
            assert step>0
            for l in range(a.slices):
                x = d.energy+l*step
                D = Section(name,a,d,x,x+step)
                D.angle = D.shrink = D.chords = D.branch_contract = True
                D.emit = emit
                D.limit_pairs,D.linkpasses,D.bisections = a.limit_pairs,a.links,a.bisect
                D.strips = a.strips
                D.interactions += tuple(t for t in combinations(D.old,2) if t not in D.bonds)
                D.estimate = active(D)
                if name[0]=='A':
                    D = light(D,True)
                D.lift(D.estimate)
                C = D.contact = Strip(D)
                emit('domain',name,i,l,float(x),float(x+step),force=True)
                print('domain',name,i,l,float(x),float(x+step),flush=True)
                F = ContractedFaces(D,a.split,a.steps)
                R = LocalRefine(D,max(80,a.steps),a.depth,a.limit_label,a.extras)
                b,A = F.passes(a.pairs,a.deep,a.show)
                emit('links',F.progress(A),float(b),force=True)
                ok = F.proof(A,a.cover,R)
                print('result',name,i,l,D.hits,ok,flush=True)
                emit('end',name,i,l,D.hits,ok,force=True)
                if not ok:
                    raise ArithmeticError('open triangular side',name,i,l)
                clear(D)
                del D,C,F,R
                gc.collect()
    assert before==files()


if __name__=='__main__':
    main()
