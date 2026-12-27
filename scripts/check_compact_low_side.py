"""Exact local consequences of the Gram bounds at more than one vertex."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gc
import os

from check_compact_wall_prices import bound_sources,write_trace
from compact_wall_pairs import Faces
from compact_wall_refine import Refine
from compact_light_end import light
from compact_row_choice import accelerator
from compact_low_side import Low,triangle_cases


def source_hashes():
    bound = bound_sources(True)
    for filename in ('compact_low_side.py',Path(__file__).name):
        bound[filename] = sha256(Path(__file__).with_name(filename).read_bytes()).hexdigest()
    return bound


def solve(D,args,tag,emit):
    D.emit = emit
    D.shrink = D.angle = D.chords = True
    D.limit_pairs = args.limit_pairs
    D.linkpasses = args.links
    D.bisections = args.bisect
    emit('start',tag,force=True)
    D.interactions += tuple(k for k in combinations(D.old,2) if k not in D.bonds)
    D.estimate = accelerator(D)
    if D.kind[0]=='A':
        D = light(D,True)
    family = Faces(D,args.split,args.steps)
    emit('prices',tag,family.progress(family.full),force=True)
    b,A = family.passes(args.pairs)
    emit('links',tag,family.progress(A),float(b),force=True)
    R = Refine(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    result = family.proof(A,args.cover,R)
    if result:
        emit('closed',tag,force=True)
    # This checker handles several distinct conditional domains in one job.
    for obj in (D,family,R,R.polygon):
        for key in dir(type(obj)):
            func = getattr(type(obj),key)
            if hasattr(func,'cache_clear'):
                func.cache_clear()
    return result


def arguments():
    parser = ArgumentParser()
    parser.add_argument('--types',nargs='+',required=True)
    parser.add_argument('--energy',type=Q,required=True)
    parser.add_argument('--labels',type=int,default=7)
    parser.add_argument('--split',type=int,default=5)
    parser.add_argument('--steps',type=int,default=42)
    parser.add_argument('--pairs',type=int,default=3)
    parser.add_argument('--cover',type=int,default=2400)
    parser.add_argument('--depth',type=int,default=28)
    parser.add_argument('--limit-label',type=int,default=26)
    parser.add_argument('--extras',type=int,default=1)
    parser.add_argument('--links',type=int,default=0)
    parser.add_argument('--bisect',type=int,default=2)
    parser.add_argument('--limit-pairs',type=int,default=500)
    parser.add_argument('--trace')
    return parser


def baseline(n):
    assert 3<=n<=10
    return Q((0,0,90,298,309,448,505,660,700,750,750)[n],1000)


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Run with assertions and watchdog')
    parser = arguments()
    parser.add_argument('--slices',type=int,default=1)
    parser.add_argument('--old',type=int)
    args = parser.parse_args()
    assert args.split>=1 and args.slices>=1 and 0<args.energy<=1
    sources = source_hashes()
    print('bindings',sources,flush=True)
    emit = write_trace(args.trace)
    for name in args.types:
        rank = int(name[1:])
        assert rank in (7,8)
        rest = args.energy-baseline(rank)
        assert rest<=Q('.2679')
        count = 0
        for d in triangle_cases():
            if args.old and args.old!=d.k:
                continue
            if d.energy>=rest:
                print(name,d.key,'direct',float(d.energy),flush=True)
                continue
            step = (rest-d.energy)/args.slices
            for l in range(args.slices):
                a,b = d.energy+step*l,d.energy+step*(l+1)
                tag = [name,d.k,d.key[1],l,float(a),float(b)]
                D = Low(name,args.energy,args.labels,d,a,b)
                if not solve(D,args,tag,emit):
                    raise ArithmeticError('open triangle cell',tag)
                print('verified',tag,flush=True)
                del D
                gc.collect()
                count += 1
        print('verified all',name,args.old or 'all',args.energy,'intervals',count,flush=True)
    assert source_hashes()==sources


if __name__=='__main__':
    main()
