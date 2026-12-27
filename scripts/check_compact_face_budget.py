"""Apply projection bounds from compact Coxeter faces to wall distances."""
from hashlib import sha256
from pathlib import Path
import os
from check_compact_low_side import arguments,write_trace,source_hashes,accelerator,light,combinations
from compact_face_budget import Heavy,HeavyRefine,Faces


def hashes():
    data = source_hashes()
    for name in ('compact_face_budget.py',Path(__file__).name):
        data[name] = sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
    return data


def run(D,args,emit,family=Faces,refiner=HeavyRefine):
    D.emit = emit
    D.shrink = D.angle = D.chords = True
    D.limit_pairs = args.limit_pairs
    D.linkpasses = args.links
    D.bisections = args.bisect
    emit('start',D.kind,str(D.E),force=True)
    D.interactions += tuple(k for k in combinations(D.old,2) if k not in D.bonds)
    D.estimate = accelerator(D)
    if D.kind[0]=='A':
        D = light(D,True)
    T = family(D,args.split,args.steps)
    emit('prices',D.kind,T.progress(T.full),force=True)
    b,A = T.passes(args.pairs,args.deep,args.show)
    emit('links',D.kind,T.progress(A),float(b),force=True)
    R = refiner(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    if not T.proof(A,args.cover,R):
        raise ArithmeticError('open wall cell',D.kind,D.E)
    emit('closed',D.kind,str(D.E),force=True)
    print('verified',D.kind,D.E,flush=True)


def common():
    parser = arguments()
    parser.add_argument('--show',type=int,default=0)
    parser.add_argument('--deep',action='store_true')
    return parser


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the serial watchdog and assertions')
    args = common().parse_args()
    assert 0<args.energy<=1 and args.split>=1
    emit = write_trace(args.trace)
    before = hashes()
    print('bindings',before,flush=True)
    for name in args.types:
        run(Heavy(name,args.energy,args.labels),args,emit)
    assert hashes()==before


if __name__=='__main__':
    main()
