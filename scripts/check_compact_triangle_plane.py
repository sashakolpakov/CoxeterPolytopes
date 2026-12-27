"""Keep both old dihedral coordinates in each polygon comparison."""
from fractions import Fraction as Q
from dataclasses import dataclass
from pathlib import Path
from hashlib import sha256
import os,gc

from check_compact_side_energy import (files as parent,common,write_trace,Strip,clear,
    LocalRefine,ContractedFaces,active,light,regression,combinations)
from compact_light_end import Metric
from compact_low_side import Low,triangle_cases,axis_price
from compact_wall import I,Z,O,S,low,up,lo,hi,J_lower
from compact_vertical_prices import orthogonal


@dataclass(frozen=True)
class Joint:
    vector: tuple
    rhs: int
    weak: tuple

    def __iter__(self):
        return iter(self.weak)


class Plane(Low):
    def __init__(self,name,args,d,a,b):
        super().__init__(name,1,args.labels,d,a,b)
        self.minimum = tuple(J_lower(w.l) for w in self.f)
        self.maximum = tuple(min(hi(b),t.u) for t in self.t)
        self.unit = ((I(1),self.kappa),(self.kappa,I(1)))
        self.axis = tuple(tuple(v/(1-self.kappa**2).root() for v in row)
                          for row in self.unit)
        self.total = O
        self.hits = 0

    def lift(self,original):
        u,v = low(self.kappa.l),up(self.kappa.u)
        G = [row+[0,0] for row in self.dmin]
        G.extend([[0]*self.r+[S+v-u,-u],[0]*self.r+[-u,S+v-u]])
        full = active(Metric(G,False))
        fixed = []
        for k,row in enumerate(self.axis):
            fixed.append(((0,)*self.r+tuple(up(w.u) for w in row),low(self.minimum[k])))
            fixed.append(((0,)*self.r+tuple(up(-w.l) for w in row),low(-self.maximum[k])))
        def estimate(rows,steps=28,limit=O):
            rows = tuple(rows)
            b = original(rows,steps,limit)
            if b>=min(self.E,limit) or not any(isinstance(w,Joint) for w in rows):
                return b
            allrows = list(fixed)
            for w in rows:
                if isinstance(w,Joint):
                    allrows.append((w.vector,w.rhs))
                else:
                    y,c = w
                    allrows.append((y+(0,0),c))
            if full(allrows,steps,O)>=1:
                self.hits += 1
                return self.E
            return b
        self.estimate = estimate

    def point(self,W,k,u,t):
        if u<=0 or t<=0:
            return
        # The box [0,u] x [0,t] is feasible by Klein convexity.
        cost = 1-hi(max(Z,1-u*u-t*t))
        V = tuple(u*w for w in self.axes[W.cell.kind.i])
        a = tuple(up(w.u) for w in V)
        b = tuple(up(t*w.u) for w in self.axis[k])
        W.rows += (Joint(a+b,low(cost),(a,low(cost-t*self.maximum[k]))),)

    def make(self,cell,mode=1):
        W = super().make(cell,mode)
        if not W:
            return
        i = cell.kind.i
        q = self.retained(i,cell.kind.retained)[2]
        z = I(cell.z0,cell.z1)
        w = I(*cell.foreign)
        B = z*w.root()
        s = W.height
        valid = []
        for j in range(2 if w.u else 1):
            g = (s-B/self.t[j])*self.wall_height
            if g.u<0 or (z.l and not (g/z).allowed(positive=not w.u)):
                continue
            if B.l>s.u*self.t[j].u:
                continue
            L = Z
            for k,t in enumerate(self.t):
                K = self.unit[j][k]
                f = self.f[k]
                v = (s-B*K*t)/self.R[i]
                L = max(L,axis_price(f,v,self.maximum[k]**2))
                D = hi(1-q.l-w.l+w.u*K.u**2)
                tip = max(Z,(s.l*t.l/z.u-w.root().u*K.u)/(D*hi(1-f.l)))
                corner = w.root().l*K.l/D
                step = S//200
                L = max(L,orthogonal(up(self.maximum[k]),min(S,low(tip))//step*step,
                                     min(S,low(corner))//step*step))
            if L*L>=self.E or self.R[i].l*L>=s.u-B.l*self.minimum[j]:
                continue
            valid.append((j,L))
        if not valid:
            return
        b = min(v for j,v in valid)
        if b>W.low[i]:
            V = list(W.low)
            V[i] = b
            W.low = tuple(V)
            W.rows += (self.row(self.axes[i],b),)
        for k,t in enumerate(self.t):
            c = (s-B*I(min(self.unit[j][k].l for j,v in valid),
                       max(self.unit[j][k].u for j,v in valid))*t)/self.R[i]
            if c.l>0:
                self.point(W,k,min(c.l,(1-self.f[k].u)/c.u),t.l)
            if not w.u:
                r = s/self.R[i]
                self.point(W,k,r.l,min(t.l,(1-r.u*r.u)/t.u))
        for sign in (1,-1):
            V = tuple(sign*w for w in W.native)
            coeff = tuple(max((sign*B*self.axis[j][k]).u for j,v in valid) for k in range(2))
            rhs = s.l-z.u*Q(11,20) if sign==1 else -s.u
            weak = max((B*self.maximum[j]).u if sign==1 else -(B*self.minimum[j]).l
                       for j,v in valid)
            a = tuple(up(v.u) for v in V)
            W.rows += (Joint(a+tuple(map(up,coeff)),low(rhs),(a,low(rhs-weak))),)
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
                D = Plane(name,a,d,x,x+step)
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
