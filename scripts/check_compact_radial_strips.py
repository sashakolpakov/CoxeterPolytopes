"""All singleton bands sharing one parameter through every native interval."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import os
import gc

from check_compact_contact_strips import bindings,common,write_trace,light,accelerator,models,clear
from compact_radial_strips import Radial,SharedTimes,Anchored


def sources():
    return {**bindings(),**{k:sha256(Path(__file__).with_name(k).read_bytes()).hexdigest()
                     for k in ('check_compact_contact_strips.py','compact_radial_strips.py',Path(__file__).name)}}


def run(D,args,emit):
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
    R = Anchored(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    b,A = T.passes(args.pairs,args.deep,args.show)
    emit('links',T.progress(A),float(b),force=True)
    ok = T.proof(A,args.cover,R)
    emit('strips',C.stats,C.anchors,force=True)
    print('strip checks, empty, tighten',D.kind,C.stats,C.anchors,flush=True)
    if not ok:
        raise ArithmeticError('insufficient common distance inequalities',D.kind,D.E,D.v)
    emit('closed',D.kind,str(D.E),force=True)
    clear(D)
    for K in (R,T,C):
        for key in dir(type(K)):
            f = getattr(type(K),key)
            if hasattr(f,'cache_clear'):
                f.cache_clear()


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use serial watchdog with assertions')
    parser = common()
    parser.add_argument('--scope',choices=('vertical','shared'),default='vertical')
    parser.add_argument('--strips',type=int,default=2)
    parser.add_argument('--slots',type=int,default=512)
    parser.add_argument('--bands',type=Q,nargs='+',default=[Q(0),Q('.19'),Q('.235'),Q('.28')])
    parser.add_argument('--time-slices',type=int,default=1)
    args = parser.parse_args()
    args.section = 'pure'
    assert 0<args.energy<=1 and args.split>=1 and args.time_slices>=1
    before = sources()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    for name in args.types:
        count = 0
        for D,R,tag in models(name,args):
            emit('domain',name,args.scope,tag,force=True)
            print('domain',name,args.scope,tag,flush=True)
            run(D,args,emit)
            del D
            gc.collect()
            count += 1
        print('radial certified',args.scope,name,args.bands[0],args.bands[-1],args.energy,count,flush=True)
    assert sources()==before


if __name__=='__main__':
    main()
