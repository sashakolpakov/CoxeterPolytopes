"""Projection and exit lengths for isolated spherical faces."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import gc
import os

from check_compact_energy_split import files as previous,test
from check_compact_contact_strips import (common,write_trace,accelerator,light,
        Prefix,clear,LocalRefine,Strip,ContractedFaces,Stepper)
from compact_face_exit import (EndSplit as SplitFace,EndConnected as WholeFace,EndAll as Full,
                              TwoFaces,Exit,Nested,radius,exit_floor,bound)
from compact_wall import Z,O
from compact_simple_support import SphericalPairs,LocalSimple,test_gram
from compact_tail_support import Tail,certifies


def files():
    names = (Path(__file__).name,'compact_simple_support.py','compact_corner_products.py','compact_tail_support.py','compact_tail_support.c','compact_face_exit.py','compact_nested_faces.py','check_compact_energy_split.py')
    return {**previous(),**{k:sha256(Path(__file__).with_name(k).read_bytes()).hexdigest()
                            for k in names}}


def domain(name,side,args):
    r = int(name[1:])
    n = args.dimension or r
    assert 9<=n<=14 and 0<args.energy<=1
    if side=='whole':
        D = (WholeFace(name,args.energy,args.labels) if r==n and n<=10
             else Full(name,n,args.energy,args.labels))
    else:
        p = args.portion if side=='left' else args.energy-args.portion
        cls = Tail if side=='right' and not args.slabs_only else SplitFace
        D = cls(name,n,args.energy,args.labels,args.k,args.slope,p,side,args.slabs)
        test(D)
    D.chamber = args.energy if r==n else O
    D.elsewhere = Z if r==n else args.foreign
    D.mark = args.marked
    D.deep = args.deep_floor
    assert not D.mark or D.n in (9,10)
    if r==n:
        D.budget = D.chamber-(D.deep if n>=11 else radius(n-2))
        assert D.budget>0
    return D


def price(D,args,emit,prefix):
    D.angle = D.shrink = D.chords = True
    D.emit = emit
    D.limit_pairs,D.linkpasses,D.bisections = args.limit_pairs,args.links,args.bisect
    D.fan,D.move_steps,D.move_groups = args.fan,args.moves,args.groups
    D.min_time,D.move_pairs = args.min_time,args.move_pairs
    D.strips,D.branch_contract = args.strips,True
    D.interactions += tuple(t for t in combinations(D.old,2) if t not in D.bonds)
    D.estimate = accelerator(D)
    if D.kind[0]=='A':
        D = light(D,True)
    if isinstance(D,SplitFace):
        D.estimate = D.additional(D.estimate)
    D.contact = Strip(D)
    assert not prefix or 2<=prefix<=D.r
    small = Prefix(D,prefix) if prefix and prefix<D.r else D
    F = ContractedFaces(small,args.split,args.steps)
    D.line_axes,D.axis_errors = small.line_axes,small.axis_errors
    emit('prices',F.progress(F.full),force=True)
    refiner = Stepper if args.moved else TwoFaces if D.r==D.n else LocalRefine
    if args.moved:
        assert D.r==D.n
    if args.simple_sets:
        assert not args.moved
        refiner = SphericalPairs if D.r==D.n else LocalSimple
        D.degree = args.simple_sets
    R = refiner(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    b,A = F.passes(args.pairs,args.deep,args.show)
    emit('links',F.progress(A),float(b),force=True)
    ok = F.proof(A,args.cover,R)
    if args.simple_sets:
        print('simple projections',D.kind,R.ade.tests,test_gram.cache_info(),flush=True)
    if isinstance(D,Tail):
        print('direct supporting rows',D.kind,D.stats,flush=True)
    print('face checks',D.kind,Nested.groups_for.cache_info(),flush=True)
    if args.moved:
        print('moved tests',D.kind,R.examined,'excluded',R.closed,flush=True)
    emit('summary',ok,D.contact.stats,force=True)
    clear(D)
    Exit.subsets.cache_clear()
    Nested.groups_for.cache_clear()
    for K in (D,R,F,D.contact):
        for key in dir(type(K)):
            f = getattr(type(K),key)
            if hasattr(f,'cache_clear'):
                f.cache_clear()
    return ok


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the watchdog and assertions')
    p = common()
    p.add_argument('--dimension',type=int)
    p.add_argument('--prefix',type=int,default=0)
    p.add_argument('--second',type=int)
    p.add_argument('--k',type=int)
    p.add_argument('--slope',type=Q)
    p.add_argument('--portion',type=Q)
    p.add_argument('--part',choices=('both','whole','left','right'),default='whole')
    p.add_argument('--slabs',type=int,default=6)
    p.add_argument('--strips',type=int,default=2)
    p.add_argument('--foreign',type=Q,default=O)
    p.add_argument('--moved',action='store_true')
    p.add_argument('--fan',type=int,default=6)
    p.add_argument('--moves',type=int,default=42)
    p.add_argument('--groups',type=int,default=0)
    p.add_argument('--min-time',type=Q,default=Q('2.1'))
    p.add_argument('--move-pairs',type=int,default=0)
    p.add_argument('--marked',action='store_true')
    p.add_argument('--scan',action='store_true')
    p.add_argument('--simple-sets',type=int,choices=(0,2,3,4,5,6),default=0)
    p.add_argument('--slabs-only',action='store_true')
    p.add_argument('--deep-floor',type=Q,default=Q('.85'))
    args = p.parse_args()
    assert 0<args.foreign<=1 and args.split>0
    assert args.deep_floor in (Q('.85'),Q('.9')) and not (args.deep_floor>Q('.85') and
                        any((args.dimension or int(t[1:]))<11 for t in args.types))
    # With m=L=1, lower row S+u>=2 implies T>=1/2 at k=2.
    assert certifies([((1,1),2)],[7],2,O,Q(1,2))
    assert not certifies([((1,1),2)],[7],2,O,Q(51,100))
    assert not test_gram(1,2,((0,1),(1,2),(2,0)))
    assert test_gram(2,1,((0,1),(1,2)))[2]==Q(3,2)
    w = exit_floor(4,(3,3,5))
    assert Q('.721')<w<Q('.722') and bound(Q('.85'),Q(1),w)<Q('.094')
    print('H4 exit',w,'cost at 17/20',bound(Q('.85'),Q(1),w),flush=True)
    before = files()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    for name in args.types:
        for side in (('left','right') if args.part=='both' else (args.part,)):
            prefix = args.second if side=='right' and args.second else args.prefix
            D = domain(name,side,args)
            emit('start',name,D.n,side,str(D.E),prefix,force=True)
            ok = price(D,args,emit,prefix)
            print('face result',name,D.n,D.E,side,args.k,args.slope,args.portion,prefix,ok,flush=True)
            if not ok and not args.scan:
                raise ArithmeticError('open face comparison',name,side)
            del D
            gc.collect()
    assert files()==before


if __name__=='__main__':
    main()
