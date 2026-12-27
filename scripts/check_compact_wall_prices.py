"""Test common-wall comparisons on complete compact component types."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import os

from compact_wall import Local,O,H,angle,angle2,up,low,initial_pools,caps


def report(D,split,steps,details):
    for i in D.old:
        hist = Counter()
        total = 0
        chosen = []
        for box in D.ranges(i,split):
            total += 1
            w = D.make(box)
            if not w:
                continue
            b = D.estimate(w.rows,steps,D.E)
            if b>=D.E:
                continue
            k = box.kind
            hist['dot' if k.label==-1 else 'tie' if len(w.forced)>1 else 'single'] += 1
            chosen.append((b,w))
        chosen.sort(key=lambda v:v[0])
        print(D.kind,'node',i+1,'profiles',total,'remaining',sum(hist.values()),
              dict(hist),'min',round(float(chosen[0][0]),7) if chosen else None,flush=True)
        for b,w in chosen[:details]:
            k = w.cell.kind
            print(' ',round(float(b),6),k.label,k.retained,
                  w.forced,w.possible,round(float(w.h.l),6),
                  [round(float(x),4) for x in w.low],flush=True)
        if not chosen:
            print('Excluded by one direction',i+1,flush=True)
            break


def describe(D,pools,C,k,steps):
    for i in D.old:
        if not pools[i]:
            continue
        scored = [(D.estimate(C+list(w.rows),steps,D.E),w) for w in pools[i]]
        low = {}
        for b,w in sorted(scored,key=lambda z:z[0]):
            p = w.cell.kind
            a = p.label,p.retained
            if a in low:
                continue
            low[a] = b
            print(i+1,'floor',round(float(b),5),a,'z/mass',tuple(round(float(t),4) for t in
                  (w.cell.z0,w.cell.z1,*w.cell.foreign)),'cuts',w.forced,'X',
                  [round(float(s),4) for s in w.low],flush=True)
            if len(low)>=k:
                break


def bound_sources(fast):
    from hashlib import sha256
    from pathlib import Path
    scripts = Path(__file__).resolve().parent
    files = ('check_compact_wall_prices','compact_wall','compact_wall_pairs',
             'compact_singleton_axis','compact_wall_refine','compact_polygon','compact_polygon_sector','compact_light_end',
             'compact_interval','check_compact_component','check_compact_projection',
             'check_compact_common_walls','check_compact_three_small')
    paths = [scripts/(k+'.py') for k in files]
    if fast:
        paths.extend(scripts/('compact_row_choice.'+s) for s in ('c','py'))
    return {p.name:sha256(p.read_bytes()).hexdigest() for p in paths}


def write_trace(filename):
    from pathlib import Path
    from time import monotonic
    import json
    if not filename:
        return lambda *a,**kw: None
    root = Path(__file__).resolve().parents[1]
    path = (root/filename).resolve()
    if path.parent!=root/'results' or path.suffix!='.jsonl' or path.exists():
        raise ValueError('Use a fresh .jsonl under results')
    start = monotonic()
    last = start
    path.touch(exist_ok=False)
    def emit(stage,*items,force=False):
        nonlocal last
        now = monotonic()
        if not force and now-last<25:
            return
        last = now
        with path.open('a') as f:
            print(json.dumps(dict(stage=stage,seconds=round(now-start,3),items=items)),file=f)
    return emit


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Run with assertions and watchdog')
    parser = ArgumentParser()
    parser.add_argument('--types',nargs='+',required=True)
    parser.add_argument('--dimension',type=int)
    parser.add_argument('--energy',type=Q,default=O)
    parser.add_argument('--labels',type=int,default=8)
    parser.add_argument('--split',type=int,default=6)
    parser.add_argument('--steps',type=int,default=18)
    parser.add_argument('--show',type=int,default=0)
    parser.add_argument('--caps',type=int,default=0)
    parser.add_argument('--pairs',type=int,default=0)
    parser.add_argument('--deep',action='store_true')
    parser.add_argument('--faces',action='store_true')
    parser.add_argument('--cover',type=int,default=0)
    parser.add_argument('--depth',type=int,default=0)
    parser.add_argument('--limit-label',type=int,default=40)
    parser.add_argument('--extras',type=int,default=1)
    parser.add_argument('--fast',action='store_true')
    parser.add_argument('--angle',action='store_true')
    parser.add_argument('--all',action='store_true')
    parser.add_argument('--light',action='store_true')
    parser.add_argument('--links',type=int,default=0)
    parser.add_argument('--bisect',type=int,default=0)
    parser.add_argument('--short',type=Q,nargs=2)
    parser.add_argument('--v',type=Q,nargs=2,default=(Q(0),Q('.28')))
    parser.add_argument('--chords',action='store_true')
    parser.add_argument('--shrink',action='store_true')
    parser.add_argument('--limit-pairs',type=int,default=0)
    parser.add_argument('--trace')
    args = parser.parse_args()
    bindings = bound_sources(args.fast)
    emit = write_trace(args.trace)
    print('bindings',bindings,flush=True)
    assert 0<args.energy<=1 and args.split>=1
    for name in args.types:
        if args.short is not None:
            from compact_singleton_axis import Single
            assert not args.dimension and args.energy>Q('.077')
            D = Single(name,args.energy,args.labels,*args.short,*args.v)
            print('singleton',D.t,D.v,'total',args.energy,flush=True)
        else:
            D = Local(name,args.dimension or int(name[1:]),args.energy,args.labels)
        D.emit = emit
        D.shrink = args.shrink
        D.chords = args.chords
        D.limit_pairs = args.limit_pairs
        D.linkpasses = args.links
        D.bisections = args.bisect
        emit('start',name,str(D.E),force=True)
        if args.all:
            from itertools import combinations
            D.interactions += tuple(k for k in combinations(D.old,2) if k not in D.bonds)
        D.angle = args.angle
        if args.fast:
            from compact_row_choice import accelerator
            D.estimate = accelerator(D)
        if args.light:
            from compact_light_end import light
            D = light(D,args.fast)
        if args.pairs:
            from compact_wall_pairs import Pairs,Faces
            T = (Faces if args.faces else Pairs)(D,args.split,args.steps)
            emit('prices',name,T.progress(T.full),force=True)
            b,A = T.passes(args.pairs,args.deep,args.show)
            print(name,'floor',float(b),'survivors',T.progress(A),flush=True)
            emit('links',name,T.progress(A),float(b),force=True)
            if args.cover:
                assert args.faces
                from compact_wall_refine import Refine
                R = Refine(D,max(80,args.steps),args.depth,args.limit_label,args.extras) if args.depth else None
                if not T.proof(A,args.cover,R):
                    raise ArithmeticError('open local price cell',D.kind,D.E)
                emit('closed',name,str(D.E),force=True)
        elif args.caps:
            pools = initial_pools(D,args.split)
            b,common = caps(D,pools,args.caps,args.steps)
            if args.show:
                describe(D,pools,common,args.show,args.steps)
            print(name,'floor',float(b),'survivors',list(map(len,pools)),flush=True)
        else:
            report(D,args.split,args.steps,args.show)

    assert bound_sources(args.fast)==bindings


if __name__=='__main__':
    main()
