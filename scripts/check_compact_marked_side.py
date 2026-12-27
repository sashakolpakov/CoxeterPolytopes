"""Transfer all possible pure anchor contacts to the other component."""
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as Q
import gc
import os

from compact_anchor_side import Outside as Base,all_anchors
from compact_face_exit import Exit
from compact_terminal_side import contacts
from compact_wall import I,O,Z,hi


def h4side(A,C):
    """Minimum second-axis coordinate needed by the extra corner."""
    assert A.key[:2]==('H4',((3,3),)) and not A.external.u
    R = A.C[0][0].root()
    h,t = A.h.root(),A.f[0].root()
    u = Q(5,8)
    for w,r,g in [(I(0),I(Q(1,2)),I(0)),*list(contacts())[1:]]:
        x = R.l*r.l
        s = x/t.u+g.l/h.u
        D = 1-w.l-g.l**2/u
        assert D<=0 or 1+A.h.l/u+(s+h.l*g.l/u)**2/D>=C*C
    assert (1-A.f[0].u)*C*C>=2
    return hi(1-A.f[0].l-1/(C*C)),t.u



class Outside(Exit,Base):
    """All exterior contacts of one small component, with the centre kept."""
    def __init__(self,name,energy,last,small,start,stop):
        super().__init__(name,energy,last,small,start,stop)
        self.chamber,self.elsewhere = energy,stop
        self.deep = Q('.85')
        self.mark = True
        assert self.n in (9,10)
        self.stronger = 0
        if small.kind=='H' and small.r==4:
            C = Q('4.7')
            b,t = h4side(small,C)
            self.stronger = (1-1/C-t*self.shift)/b
            assert not any(u for _,u in self.external(True))

    def make(self,cell,mode=1):
        w = super().make(cell,mode)
        if not w or not self.stronger:
            return w
        i = cell.kind.i
        assert not cell.foreign[1]
        t = w.height.l/self.R[i].u
        if t*t+self.rest.f[0].l>1 and self.stronger>w.low[i]:
            v = list(w.low)
            v[i] = self.stronger
            w.low = tuple(v)
            w.rows += (self.row(self.axes[i],self.stronger),)
        return w



from check_compact_contact_strips import bindings,solve,common,write_trace,LocalRefine


def sources():
    paths = ('compact_anchor_side.py','compact_terminal_side.py','check_compact_contact_strips.py',
             'check_compact_anchors.py','check_compact_light.py','compact_face_exit.py',
             'compact_nested_faces.py','check_compact_energy_split.py',
             'compact_energy_split.py',Path(__file__).name)
    ref = 'research/global_formulation/compact_marked_wall.md'
    return {**bindings(),ref:sha256(Path(ref).read_bytes()).hexdigest(),**{k:sha256(Path(__file__).with_name(k).read_bytes()).hexdigest()
                           for k in paths}}


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use serial watchdog and enable assertions')
    p = common()
    p.add_argument('--small',type=int,required=True,choices=(3,4))
    p.add_argument('--threshold',type=Q,default=Q('.414'))
    p.add_argument('--min-large',type=Q,default=Q('.448'))
    p.add_argument('--slices',type=int,default=1)
    p.add_argument('--strips',type=int,default=2)
    p.add_argument('--branch',action='store_true')
    args = p.parse_args()
    args.prefix = 0
    args.fan,args.moves,args.groups,args.min_time,args.move_pairs = 0,0,0,0,0
    assert 0<args.energy<=1 and args.split>0 and args.slices>0
    assert 0<args.threshold<=Q('.414') and 0<args.min_large<args.energy
    before = sources()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    cap = min(args.threshold,args.energy-args.min_large)
    options = all_anchors(args.small)
    assert options and all(not R.external.u for R in options)
    for name in args.types:
        assert int(name[1:])+args.small in (9,10)
        cases = 0
        for k,R in enumerate(options):
            start = R.price
            if start>=cap:
                continue
            step = (cap-start)/args.slices
            for i in range(args.slices):
                a,b = start+i*step,start+(i+1)*step
                emit('anchor',name,k,i,str(R.key),str(a),str(b),force=True)
                print('anchor',name,k,i,R.key,float(a),float(b),flush=True)
                D = Outside(name,args.energy,args.labels,R,a,b)
                solve(D,args,LocalRefine,emit)
                Outside.groups_for.cache_clear()
                Exit.subsets.cache_clear()
                del D
                gc.collect()
                cases += 1
        assert cases
        print('side covered',name,args.small,cap,args.min_large,args.energy,cases,flush=True)
    assert sources()==before


if __name__=='__main__':
    main()
