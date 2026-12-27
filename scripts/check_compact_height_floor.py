"""Use a pure wall on a different component to control all small heights."""
from hashlib import sha256
from pathlib import Path
import os
from fractions import Fraction as Q
from compact_wall import I,Local
from check_compact_common_walls import low_dihedrals
from check_compact_face_budget import common,hashes,run,write_trace
from compact_wall_refine import Refine


class Floor(Local):
    def __init__(self,name,n,energy,last,h):
        super().__init__(name,n,energy,last)
        self.h = h
        assert 0<h<=Q(1,4)

    def make(self,cell,mode=1):
        w = super().make(cell,mode)
        if w and w.h.u>=self.h*cell.z0**2:
            return w


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the serial watchdog and assertions')
    parser = common()
    parser.add_argument('--min-height',type=Q,default=Q('.1543'))
    parser.add_argument('--dimension',type=int,default=10)
    args = parser.parse_args()
    assert 0<args.energy<=1 and args.split>=1
    emit = write_trace(args.trace)
    def bound():
        return {**hashes(),Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()}
    before = bound()
    print('bindings',before,flush=True)
    assert Q('.1543')*Q('1.62')<Q(1,4)
    for d in low_dihedrals():
        if d.energy<Q('.135'):
            assert not d.w and d.H<Q('1.62')
    for name in args.types:
        D = Floor(name,args.dimension,args.energy,args.labels,args.min_height)
        run(D,args,emit,refiner=Refine)
    assert bound()==before


if __name__=='__main__':
    main()
