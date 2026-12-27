"""Bound a component with either a singleton or a low dihedral, ambient rank through 14.

The lower threshold for the large component is an explicit hypothesis.
The one- and two-direction cases are complete under the stated price.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import os
import gc

from check_compact_contact_strips import common,LocalRefine,write_trace
from check_compact_radial_strips import sources
from compact_wall import I,O,Z,T,lo,hi,J_lower,Local
from compact_low_side import triangle_cases


from itertools import combinations
from compact_contact_strips import Strip,ContractedFaces
from compact_radial_strips import Radial,SharedTimes,Anchored
from compact_active_set import active
from compact_light_end import light
from compact_side_energy import Triangle,Small,Singleton,price,regression
from check_compact_contact_strips import clear


def check(D,args,emit):
    D.angle = D.shrink = D.chords = D.branch_contract = True
    D.emit = emit
    D.stepside = args.two_steps
    D.limit_pairs,D.linkpasses,D.bisections = args.limit_pairs,args.links,args.bisect
    D.strips = args.strips
    D.interactions += tuple(t for t in combinations(D.old,2) if t not in D.bonds)
    D.estimate = active(D)
    if D.kind[0]=='A':
        D = light(D,True)
    D.estimate = price(D,D.estimate)
    single = args.side==1
    C = D.contact = Radial(D,args.slots) if single else Strip(D)
    emit('start',D.kind,str(D.E),force=True)
    F = (SharedTimes if single else ContractedFaces)(D,args.split,args.steps)
    emit('prices',F.progress(F.full),force=True)
    R = (Anchored if single else LocalRefine)(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    b,A = F.passes(args.pairs,args.deep,args.show)
    emit('links',F.progress(A),float(b),force=True)
    ok = F.proof(A,args.cover,R)
    print('common height checks',D.kind,C.stats,D.together,ok,flush=True)
    emit('end',D.kind,ok,D.together,force=True)
    if not ok:
        raise ArithmeticError('unresolved common height',D.kind,args.side)
    clear(D)
    for K in (R,F,C):
        for key in dir(type(K)):
            f = getattr(type(K),key)
            if hasattr(f,'cache_clear'):
                f.cache_clear()


def files():
    names = (Path(__file__).name,'compact_active_set.py','compact_active_set.c','compact_side_energy.py','check_compact_radial_strips.py','compact_low_side.py')
    doc = 'research/global_formulation/compact_marked_wall.md'
    return {doc:sha256(Path(doc).read_bytes()).hexdigest(),**sources(),**{s:sha256(Path(__file__).with_name(s).read_bytes()).hexdigest()
                            for s in names}}


def cases(name,args):
    r = int(name[1:])
    cost = args.energy-args.large
    assert 5<=r<=14-args.side and 0<cost<=Q('.2679')
    if args.side==2:
        assert not args.bands and not args.window
        for d in triangle_cases():
            if args.old and args.old!=d.k or d.energy>=cost:
                continue
            step = (cost-d.energy)/args.slices
            for l in range(args.slices):
                a,b = d.energy+step*l,d.energy+step*(l+1)
                yield Triangle(name,args.energy,args.labels,d,a,b),[str(d.key),l,str(a),str(b)]
        return
    assert not args.old
    D = Local(name,r+1,O)
    # Each nonzero contact on this spherical component would cost
    # at least D_ii/4. The contact bound then forces the singleton pure.
    minimum = min(y.l for y in D.d)/4
    assert cost*(3+cost)<minimum*(1+cost)**2,(name,minimum,cost)
    if args.window:
        a,b = args.window
        assert 0<=a<b<=1 and a*a<T(cost) and not args.bands
        b = min(b,hi(T(cost)))
        step = (b-a)/args.slices
        for k in range(args.slices):
            t = I(a+step*k,a+step*(k+1))
            h = I(J_lower(t.l**2),min(t.u,hi(cost)))
            tag = ['t',str(t.l),str(t.u)]
            if h.u**2<=Q('.077'):
                yield Small(name,args.energy,args.labels,h.l,h.u,t.l,t.u),tag
            else:
                yield Singleton(name,args.energy,args.labels,(None,0,I(0),t,h)),tag
        return
    v = args.bands or [Z,hi(cost)]
    assert v[0]==0 and v[-1]**2>=cost and all(a<b for a,b in zip(v,v[1:]))
    for a,b in zip(v,v[1:]):
        assert a*a<cost
        tmax = hi(T(min(b*b,cost)))
        assert tmax<1
        step = (tmax-a)/args.slices
        for k in range(args.slices):
            t = I(a+k*step,a+(k+1)*step)
            h = I(max(a,J_lower(t.l**2)),min(b,t.u,hi(cost)))
            tag = [str(a),str(b),k]
            if b<=Q('.28') and b*b<=Q('.077'):
                yield Small(name,args.energy,args.labels,a,b,t.l,t.u),tag
            else:
                yield Singleton(name,args.energy,args.labels,(None,0,I(0),t,h)),tag


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Run with assertions and the single job watchdog')
    p = common()
    p.add_argument('--side',type=int,required=True,choices=(1,2))
    p.add_argument('--large',type=Q,required=True)
    p.add_argument('--bands',type=Q,nargs='+')
    p.add_argument('--slices',type=int,default=1)
    p.add_argument('--old',type=int)
    p.add_argument('--window',type=Q,nargs=2)
    p.add_argument('--two-steps',action='store_true')
    p.add_argument('--strips',type=int,default=2)
    p.add_argument('--slots',type=int,default=512)
    p.add_argument('--prefix',type=int,default=0)
    args = p.parse_args()
    args.fan,args.moves,args.groups,args.min_time,args.move_pairs = 0,0,0,0,0
    args.branch = True
    assert 0<args.large<args.energy<=1 and args.slices>0 and args.split>0
    assert not args.prefix
    before = files()
    regression()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    for name in args.types:
        count = 0
        for D,tag in cases(name,args):
            print('region',name,args.side,tag,flush=True)
            emit('domain',name,args.side,tag,force=True)
            check(D,args,emit)
            count += 1
            del D
            gc.collect()
        assert count or args.side==2 and not args.old
        scope = ('window',*map(str,args.window)) if args.window else args.old or 'all'
        print('tail covered',name,args.side,scope,args.energy,args.large,count,flush=True)
    assert files()==before


if __name__=='__main__':
    main()
