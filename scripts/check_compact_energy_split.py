"""Full component comparison with two quadratic parts and a common slope."""
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
import gc
import os

from check_compact_contact_strips import bindings,common,write_trace,clear,Prefix,Stepper
from compact_contact_strips import Strip,LocalRefine,ContractedFaces
from compact_energy_split import Oriented,accelerator
from compact_wall import O,Z,S,hi,lo


def files():
    names = (Path(__file__).name,'check_compact_contact_strips.py','compact_energy_split.py')
    return {**bindings(),**{s:sha256(Path(__file__).with_name(s).read_bytes()).hexdigest()
                            for s in names}}


def test(D):
    # Root to spatial basis and inverse basis, all signs of the row.
    k = D.k
    K = D.kind[0]
    def verify(y):
        v,b = D.transform((y,0))
        if D.left:
            w = list(v)+[0]*(D.r-k)
        else:
            w = [v[0]]*k+list(v[1:])
        r = y if D.left else y[::-1]
        for j in range(D.r-1):
            assert sum(w[:j+1])>=r[j] or K=='D' and j==D.r-2
        if K=='D':
            assert sum(w[:-1])-w[-1]>=2*r[-2]
            assert sum(w)>=2*r[-1]
        else:
            assert sum(w)>=D.end(r[-1])
        if D.left:
            assert b<=-D.L*sum(w)
    for i in D.old:
        for sign in (1,-1):
            verify(tuple(sign*S*int(i==j) for j in D.old))
            verify(tuple(sign*((1+11*j+17*i)%13-5)*S for j in D.old))


def price(D,args,emit):
    test(D)
    D.angle = D.shrink = D.chords = True
    D.emit = emit
    D.limit_pairs,D.linkpasses,D.bisections = args.limit_pairs,args.links,args.bisect
    D.fan,D.move_steps,D.move_groups = args.fan,args.moves,args.groups
    D.min_time,D.move_pairs = args.min_time,args.move_pairs
    D.strips,D.branch_contract = args.strips,True
    D.interactions += tuple(t for t in combinations(D.old,2) if t not in D.bonds)
    D.estimate = D.additional(accelerator(D))
    D.contact = Strip(D)
    assert 2<=args.prefix<=D.r
    emit('start',D.kind,D.n,D.left,str(D.p),str(D.L),D.k,args.prefix,force=True)
    small = Prefix(D,args.prefix) if args.prefix<D.r else D
    print('caps',[round(float(a),6) for a in D.prefix_cap],flush=True)
    T = ContractedFaces(small,args.split,args.steps)
    D.line_axes,D.axis_errors = small.line_axes,small.axis_errors
    emit('prices',T.progress(T.full),force=True)
    refiner = Stepper if args.moved else LocalRefine
    R = refiner(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    b,A = T.passes(args.pairs,args.deep,args.show)
    emit('links',T.progress(A),float(b),force=True)
    ok = T.proof(A,args.cover,R)
    emit('summary',ok,D.stats,D.contact.stats,force=True)
    print('checks, slabs, exclusions',D.kind,D.stats,D.contact.stats,flush=True)
    if args.moved:
        print('moved tests',D.kind,R.examined,'excluded',R.closed,flush=True)
    clear(D)
    for K in (R,T,D.contact):
        for key in dir(type(K)):
            f = getattr(type(K),key)
            if hasattr(f,'cache_clear'):
                f.cache_clear()
    return ok


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Enable assertions under the watchdog')
    p = common()
    p.add_argument('--dimension',type=int)
    p.add_argument('--k',type=int,required=True)
    p.add_argument('--slope',type=Q,required=True)
    p.add_argument('--portion',type=Q,required=True)
    p.add_argument('--part',choices=('left','right','both'),default='both')
    p.add_argument('--prefix',type=int,required=True)
    p.add_argument('--second',type=int)
    p.add_argument('--slabs',type=int,default=6)
    p.add_argument('--strips',type=int,default=2)
    p.add_argument('--moved',action='store_true')
    p.add_argument('--fan',type=int,default=6)
    p.add_argument('--moves',type=int,default=42)
    p.add_argument('--groups',type=int,default=0)
    p.add_argument('--min-time',type=Q,default=Q('2.1'))
    p.add_argument('--move-pairs',type=int,default=0)
    p.add_argument('--scan',action='store_true')
    args = p.parse_args()
    assert 0<args.portion<args.energy<=1 and args.split>0
    before = files()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    first = args.prefix
    for name in args.types:
        n = args.dimension or int(name[1:])
        if args.moved:
            assert int(name[1:])==n
        for side in ('left','right'):
            if args.part not in ('both',side):
                continue
            args.prefix = first if side=='left' or not args.second else args.second
            p = args.portion if side=='left' else args.energy-args.portion
            print('part',name,n,side,p,args.k,args.slope,args.prefix,flush=True)
            D = Oriented(name,n,args.energy,args.labels,args.k,args.slope,p,side,args.slabs)
            ok = price(D,args,emit)
            print('split result',name,n,args.energy,side,p,args.k,args.slope,args.prefix,ok,flush=True)
            if not ok and not args.scan:
                raise ArithmeticError('open quadratic region',name,side,p)
            del D
            gc.collect()
    assert files()==before


if __name__=='__main__':
    main()
