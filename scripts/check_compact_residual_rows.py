"""Local projection rows with signed-distance and optional wall bounds."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import os
import gc

from check_compact_contact_strips import bindings,models,common,solve,write_trace
from check_compact_radial_strips import sources,clear,light,accelerator,combinations,Radial,SharedTimes
from compact_radial_strips import Anchored
from compact_face_budget import Heavy
from compact_wall import I,O,Z,Local
from compact_residual_rows import Unrestricted,Connected,Schur,DistanceCap,ForeignFace
from compact_vertical_prices import Vertical
from compact_singleton_pair import Shared,domains


def files(args):
    paths = [Path(__file__).with_name(p) for p in
             ('check_compact_radial_strips.py','compact_residual_rows.py',Path(__file__).name)]
    d = {p.name:sha256(p.read_bytes()).hexdigest() for p in paths}
    if args.height_cap:
        p = Path(__file__).parents[1]/'research/global_formulation/compact_marked_wall.md'
        print('mark',sha256(p.read_bytes()).hexdigest(),flush=True)
    return {**sources(),**d}


class Weighted(DistanceCap,Heavy):
    pass


class Conditional(DistanceCap,Local):
    pass


class Tilt(DistanceCap,ForeignFace,Shared):
    pass


class Stand(DistanceCap,ForeignFace,Vertical):
    pass


class SingletonProof(Schur,Anchored):
    pass


def add_options(D,args):
    D.schur_masks = args.schur_masks
    D.triplets = args.triplets
    D.height_cap = args.height_cap
    D.outside_cap = D.v.u**2 if hasattr(D,'v') else args.outside
    assert 0<=D.outside_cap<=1
    if D.height_cap:
        assert D.n in (9,10) and D.height_cap>=Q('.55')


def times(D,args,emit):
    D.angle = D.shrink = D.chords = True
    D.emit = emit
    D.limit_pairs = args.limit_pairs
    D.bisections = args.bisect
    D.linkpasses = args.links
    D.strips,D.branch_contract = args.strips,True
    D.interactions += tuple(t for t in combinations(D.old,2) if t not in D.bonds)
    D.estimate = accelerator(D)
    if D.kind[0]=='A':
        D = light(D,True)
    C = D.contact = Radial(D,args.slots)
    emit('start',D.kind,str(D.E),force=True)
    T = SharedTimes(D,args.split,args.steps)
    emit('prices',T.progress(T.full),force=True)
    R = SingletonProof(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    b,A = T.passes(args.pairs,args.deep,args.show)
    emit('links',T.progress(A),float(b),force=True)
    ok = T.proof(A,args.cover,R)
    emit('residual',R.stats,C.stats,C.anchors,force=True)
    print('residual and radial tests',D.kind,R.stats,C.stats,C.anchors,flush=True)
    if not ok:
        raise ArithmeticError('open common distance interval',D.kind,D.E,D.v)
    emit('closed',D.kind,str(D.E),force=True)
    clear(D)
    for K in (R,T,C):
        for key in dir(type(K)):
            f = getattr(type(K),key)
            if hasattr(f,'cache_clear'):
                f.cache_clear()


def cases(name,args):
    r = int(name[1:])
    if args.scope=='component':
        yield Conditional(name,args.dimension or r,args.energy,args.labels),Unrestricted,[args.dimension or r]
    elif args.scope=='connected':
        assert r in (9,10)
        yield Weighted(name,args.energy,args.labels),Connected,[r]
    elif args.scope=='vertical':
        for D,R,tag in models(name,args):
            a,b,i = tag
            yield Stand(name,args.energy,args.labels,Q(a),Q(b),D.t.l,D.t.u),SingletonProof,tag
    else:
        v = args.bands
        assert 0<=v[0]<v[-1]<1 and all(a<b for a,b in zip(v,v[1:]))
        for a,b in zip(v,v[1:]):
            for d in domains(name,args.energy,a,b,args.time_slices):
                j,k,w,t,h = d
                if k and args.section=='pure' or not k and args.section=='tilted':
                    continue
                R = Unrestricted if k else SingletonProof
                yield Tilt(name,args.energy,args.labels,d),R,[str(a),str(b),j,k,str(t),str(h)]


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the serial watchdog with assertions')
    p = common()
    p.add_argument('--scope',choices=('connected','component','vertical','shared'),default='connected')
    p.add_argument('--height-cap',type=Q,default=Q(0))
    p.add_argument('--outside',type=Q,default=Q(1))
    p.add_argument('--dimension',type=int)
    p.add_argument('--prefix',type=int,default=0)
    p.add_argument('--schur-masks',type=int,default=1)
    p.add_argument('--triplets',action='store_true')
    p.add_argument('--slots',type=int,default=512)
    p.add_argument('--strips',type=int,default=2)
    p.add_argument('--bands',nargs='+',type=Q,default=[Z,Q('.2'),Q('.28')])
    p.add_argument('--time-slices',type=int,default=1)
    p.add_argument('--section',choices=('pure','tilted','all'),default='all')
    args = p.parse_args()
    assert 0<args.energy<=1 and args.split>0 and args.time_slices>0 and args.height_cap>=0
    args.fan,args.moves,args.groups,args.min_time,args.move_pairs = 0,0,0,0,0
    args.branch = True
    before = files(args)
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    for name in args.types:
        count = 0
        for D,check,tag in cases(name,args):
            add_options(D,args)
            print('domain',name,args.scope,args.height_cap,tag,flush=True)
            emit('domain',name,args.scope,str(args.height_cap),tag,force=True)
            if check is SingletonProof:
                assert not args.prefix
                times(D,args,emit)
            else:
                solve(D,args,check,emit)
            del D
            gc.collect()
            count += 1
        print('verified residual',name,args.scope,args.height_cap,args.energy,count,flush=True)
    assert files(args)==before


if __name__=='__main__':
    main()
