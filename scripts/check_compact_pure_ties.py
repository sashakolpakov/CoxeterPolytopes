"""How much can a component cost without a pure shared wall?"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import os
import gc
from compact_wall import Local
from check_compact_contact_strips import (common,bindings,LocalRefine,solve,write_trace)
from check_compact_anchors import all_anchors


class NoPure(Local):
    def make(self,cell,mode=1):
        if not cell.foreign[1] and len(cell.kind.cuts)>1:
            return
        return super().make(cell,mode)


def sources():
    names = ('check_compact_contact_strips.py','check_compact_light.py','check_compact_anchors.py',
             'check_compact_dihedral_pair.py',Path(__file__).name)
    return {**bindings(),**{k:sha256(Path(__file__).with_name(k).read_bytes()).hexdigest() for k in names}}


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Enable the watchdog and assertions')
    p = common()
    p.add_argument('--strips',type=int,default=2)
    p.add_argument('--dimension',type=int,default=10)
    p.add_argument('--catalogue',action='store_true')
    args = p.parse_args()
    args.branch = True
    args.prefix = 0
    args.fan,args.moves,args.groups,args.min_time,args.move_pairs = 0,0,0,0,0
    assert 0<args.energy<=1 and args.split>0 and args.dimension in (9,10)
    before = sources()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    if args.catalogue:
        for r in sorted(set(int(k[1:]) for k in args.types)):
            for A in all_anchors(r,args.energy):
                if A.key[0] in args.types:
                    print('candidate',A.key,A.J,float(A.price),float(A.h.u),flush=True)
    for name in args.types:
        D = NoPure(name,args.dimension,args.energy,args.labels)
        solve(D,args,LocalRefine,emit)
        print('no pure tie excluded',name,args.dimension,args.energy,flush=True)
        del D
        gc.collect()
    assert sources()==before


if __name__=='__main__':
    main()
