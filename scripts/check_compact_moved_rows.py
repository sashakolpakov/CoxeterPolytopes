"""Distance comparisons in all wall cells of a set of initial directions."""
import os
from hashlib import sha256
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations

from check_compact_face_budget import hashes,common,write_trace,accelerator,light,Heavy
from compact_moved_rows import Moved
from compact_wall import Local,up
from compact_wall_pairs import Faces


class Prefix:
    """Keep the complete Gram and all wall contacts in each chosen direction."""
    def __init__(self,D,k):
        self.base = D
        self.r = k
        self.old = tuple(range(k))
        self.bonds = tuple((i,j) for i,j,m in D.edges if max(i,j)<k)
        self.interactions = self.bonds+tuple(t for t in combinations(self.old,2) if t not in self.bonds)
        # Use the ordinary angular bound at all positions. Weighted
        # energy and explicit prefix caps still use the full rank.
        self.light = 0

    def __getattr__(self,key):
        return getattr(self.base,key)

    @lru_cache(None)
    def axis_targets(self):
        return [(I,tuple(up(sum(self.axes[i][k].u for i in I)) for k in self.base.old))
                for I in ([(i,) for i in self.old]+list(self.interactions))]


def inputs():
    return {**hashes(),**{s:sha256(Path(__file__).with_name(s).read_bytes()).hexdigest()
                          for s in (Path(__file__).name,'compact_moved_rows.py')}}


def solve(name,args,emit):
    n = int(name[1:])
    assert not args.prefix or 2<=args.prefix<=n
    D = Heavy(name,args.energy,args.labels) if n in (9,10) else Local(name,n,args.energy,args.labels)
    D.angle = D.shrink = D.chords = True
    D.emit = emit
    D.limit_pairs = args.limit_pairs
    D.bisections = args.bisect
    D.linkpasses = args.links
    D.fan,D.move_steps,D.move_groups = args.fan,args.moves,args.groups
    D.min_time,D.move_pairs = args.min_time,args.move_pairs
    D.interactions += tuple(t for t in combinations(D.old,2) if t not in D.bonds)
    D.estimate = accelerator(D)
    if D.kind[0]=='A':
        D = light(D,True)
    emit('start',name,str(D.E),args.prefix,force=True)
    small = Prefix(D,args.prefix) if args.prefix and args.prefix<n else D
    T = Faces(small,args.split,args.steps)
    D.line_axes,D.axis_errors = small.line_axes,small.axis_errors
    emit('prices',T.progress(T.full),force=True)
    R = Moved(D,max(80,args.steps),args.depth,args.limit_label,args.extras)
    b,A = T.passes(args.pairs,args.deep,args.show)
    emit('links',T.progress(A),float(b),force=True)
    ok = T.proof(A,args.cover,R)
    emit('moves',R.examined,R.closed,force=True)
    print('moved tests',name,R.examined,'excluded',R.closed,flush=True)
    if not ok:
        raise ArithmeticError('open moved cell',D.kind,D.E,args.prefix)
    emit('closed',name,str(D.E),force=True)


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the serial scientific watchdog')
    parser = common()
    parser.add_argument('--prefix',type=int,default=0)
    parser.add_argument('--fan',type=int,default=5)
    parser.add_argument('--moves',type=int,default=42)
    parser.add_argument('--groups',type=int,default=0)
    parser.add_argument('--min-time',type=Q,default=Q('2.1'))
    parser.add_argument('--move-pairs',type=int,default=0)
    args = parser.parse_args()
    assert 0<args.energy<=1 and args.split>=1 and args.fan>=1
    before = inputs()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    for name in args.types:
        solve(name,args,emit)
    assert inputs()==before


if __name__=='__main__':
    main()
