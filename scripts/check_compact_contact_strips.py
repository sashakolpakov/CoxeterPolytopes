"""Apply exact two-direction distance contractions in a complete component scope."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import gc
import os

from check_compact_face_budget import hashes,common,write_trace,accelerator,light,Heavy,HeavyRefine
from check_compact_moved_rows import Prefix,inputs
from check_compact_singleton_pair import sources,clear
from compact_moved_rows import Moved
from compact_singleton_pair import Shared,domains
from compact_vertical_prices import Vertical
from compact_wall import Local
from compact_contact_strips import Contract,Strip,LocalRefine,ContractedFaces


def bindings():
    return {**sources(),**inputs(),**{s:sha256(Path(__file__).with_name(s).read_bytes()).hexdigest()
                                      for s in (Path(__file__).name,'compact_contact_strips.py')}}


class Stepper(Contract,Moved):
    pass


class PairFace(Contract,HeavyRefine):
    pass


def solve(D,args,refiner,emit):
    assert not args.prefix or 2<=args.prefix<=D.r
    D.angle = D.shrink = D.chords = True
    D.emit = emit
    D.limit_pairs = args.limit_pairs
    D.bisections = args.bisect
    D.linkpasses = args.links
    D.fan,D.move_steps,D.move_groups = args.fan,args.moves,args.groups
    D.min_time,D.move_pairs = args.min_time,args.move_pairs
    D.strips,D.branch_contract = args.strips,args.branch
    D.interactions += tuple(t for t in combinations(D.old,2) if t not in D.bonds)
    D.estimate = accelerator(D)
    if D.kind[0]=='A':
        D = light(D,True)
    D.contact = Strip(D)
    emit('start',D.kind,str(D.E),args.prefix,force=True)
    small = Prefix(D,args.prefix) if args.prefix and args.prefix<D.r else D
    T = ContractedFaces(small,args.split,args.steps)
    D.line_axes,D.axis_errors = small.line_axes,small.axis_errors
    emit('prices',T.progress(T.full),force=True)
    R = refiner(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    b,A = T.passes(args.pairs,args.deep,args.show)
    emit('links',T.progress(A),float(b),force=True)
    ok = T.proof(A,args.cover,R)
    emit('strips',D.contact.stats,force=True)
    print('strip checks, empty, tighten',D.kind,D.contact.stats,flush=True)
    if isinstance(R,Moved):
        print('moved tests',D.kind,R.examined,'excluded',R.closed,flush=True)
    if not ok:
        raise ArithmeticError('open component interval',D.kind,D.E,args.prefix)
    emit('closed',D.kind,str(D.E),force=True)
    clear(D)
    for K in (R,T,D.contact):
        for key in dir(type(K)):
            f = getattr(type(K),key)
            if hasattr(f,'cache_clear'):
                f.cache_clear()


def models(name,args):
    n = int(name[1:])
    if args.scope in ('vertical','shared'):
        v = args.bands
        assert 0<=v[0]<v[-1]<1 and all(a<b for a,b in zip(v,v[1:]))
        assert n in (8,9)
        for a,b in zip(v,v[1:]):
            if args.scope=='vertical':
                assert b<=Q('.28')
                w = Vertical(name,args.energy,args.labels,a,b).t
                dt = (w.u-w.l)/args.time_slices
                for i in range(args.time_slices):
                    T = (w.l+dt*i,w.l+dt*(i+1))
                    yield Vertical(name,args.energy,args.labels,a,b,*T),LocalRefine,[str(a),str(b),i]
            else:
                for d in domains(name,args.energy,a,b,args.time_slices):
                    j,k,w,t,h = d
                    if not k and args.section=='tilted' or k and args.section=='pure':
                        continue
                    yield Shared(name,args.energy,args.labels,d),LocalRefine,[str(a),str(b),j,k,str(t),str(h)]
        return
    if args.scope=='component':
        yield Local(name,args.dimension or n,args.energy,args.labels),LocalRefine,[args.dimension or n]
        return
    if n in (9,10):
        D = Heavy(name,args.energy,args.labels)
        refiner = PairFace
    else:
        D = Local(name,n,args.energy,args.labels)
        refiner = LocalRefine
    if args.scope=='moved':
        refiner = Stepper
    yield D,refiner,[n]


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the serial watchdog and assertions')
    parser = common()
    parser.add_argument('--scope',choices=('component','connected','moved','vertical','shared'),
                        default='connected')
    parser.add_argument('--dimension',type=int)
    parser.add_argument('--prefix',type=int,default=0)
    parser.add_argument('--fan',type=int,default=6)
    parser.add_argument('--moves',type=int,default=42)
    parser.add_argument('--groups',type=int,default=0)
    parser.add_argument('--min-time',type=Q,default=Q('2.1'))
    parser.add_argument('--move-pairs',type=int,default=0)
    parser.add_argument('--strips',type=int,default=2)
    parser.add_argument('--branch',action='store_true')
    parser.add_argument('--bands',type=Q,nargs='+',default=[Q(0),Q('.19'),Q('.235'),Q('.28')])
    parser.add_argument('--time-slices',type=int,default=1)
    parser.add_argument('--section',choices=('all','pure','tilted'),default='all')
    args = parser.parse_args()
    assert 0<args.energy<=1 and args.split>=1 and args.fan>=1 and args.time_slices>=1
    if args.dimension:
        assert args.scope=='component'
    before = bindings()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    for name in args.types:
        count = 0
        for D,R,tag in models(name,args):
            emit('domain',name,args.scope,tag,force=True)
            print('domain',name,args.scope,tag,flush=True)
            solve(D,args,R,emit)
            del D
            gc.collect()
            count += 1
        print('certified',args.scope,name,args.energy,count,flush=True)
    assert bindings()==before


if __name__=='__main__':
    main()
