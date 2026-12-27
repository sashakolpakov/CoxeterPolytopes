"""Check all selected singleton bands using one observed vertical distance."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import gc
import os
from check_compact_face_budget import common,hashes,run,write_trace
from compact_vertical_prices import Vertical,short
from compact_wall_pairs import Faces
from compact_wall_refine import Refine


def source_set():
    return {**hashes(),**{k:sha256(Path(__file__).with_name(k).read_bytes()).hexdigest()
                          for k in ('compact_vertical_prices.py',Path(__file__).name)}}


def clear(D):
    for cls in (Faces,Refine,type(D)):
        for key in dir(cls):
            function = getattr(cls,key)
            if hasattr(function,'cache_clear'):
                function.cache_clear()


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use serial watchdog and assertions')
    parser = common()
    parser.add_argument('--bands',type=Q,nargs='+',default=[Q(0),Q('.19'),Q('.235'),Q('.28')])
    parser.add_argument('--time-slices',type=int,default=1)
    args = parser.parse_args()
    assert 0<args.energy<=1 and args.split>0 and args.time_slices>=1
    v = args.bands
    assert 0<=v[0]<v[-1]<=Q('.28') and all(a<b for a,b in zip(v,v[1:]))
    before = source_set()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    for name in args.types:
        assert int(name[1:]) in (8,9)
        for a,b in zip(v,v[1:]):
            assert a*a<short
            I = Vertical(name,args.energy,args.labels,a,b).t
            step = (I.u-I.l)/args.time_slices
            for i in range(args.time_slices):
                t = (I.l+i*step,I.l+(i+1)*step)
                D = Vertical(name,args.energy,args.labels,a,b,*t)
                print('vertical',name,a,b,i,args.time_slices,D.t,D.v,flush=True)
                emit('vertical',name,str(a),str(b),i,force=True)
                run(D,args,emit,refiner=Refine)
                clear(D)
                del D
                gc.collect()
        print('vertical covered',name,v[0],v[-1],args.energy,flush=True)
    assert source_set()==before


if __name__=='__main__':
    main()
