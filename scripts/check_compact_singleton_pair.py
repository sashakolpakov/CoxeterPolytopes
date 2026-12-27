"""Check distance inequalities with and without a tilted singleton normal."""
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as Q
import gc
import os

from check_compact_vertical_prices import common,source_set,run,write_trace,clear,Refine
from compact_singleton_pair import domains,Shared


def sources():
    return {**source_set(),**{p:sha256(Path(__file__).with_name(p).read_bytes()).hexdigest()
                             for p in (Path(__file__).name,'compact_singleton_pair.py')}}


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Run under the scientific watchdog and enable assertions')
    parser = common()
    parser.add_argument('--bands',type=Q,nargs='+',required=True)
    parser.add_argument('--time-slices',type=int,default=1)
    parser.add_argument('--section',choices=('all','pure','tilted'),default='all')
    args = parser.parse_args()
    assert 0<args.energy<=1 and args.split>=1 and args.time_slices>=1
    before = sources()
    print('bindings',before,flush=True)
    emit = write_trace(args.trace)
    v = args.bands
    assert 0<=v[0]<v[-1]<1 and all(a<b for a,b in zip(v,v[1:]))
    for name in args.types:
        count = 0
        for a,b in zip(v,v[1:]):
            for d in domains(name,args.energy,a,b,args.time_slices):
                j,k,w,t,h = d
                if not k and args.section=='tilted' or k and args.section=='pure':
                    continue
                D = Shared(name,args.energy,args.labels,d)
                print('section',name,a,b,j,k,t,h,flush=True)
                emit('section',name,str(a),str(b),j,k,str(t),str(h),force=True)
                run(D,args,emit,refiner=Refine)
                clear(D)
                del D
                gc.collect()
                count += 1
        print('sections certified',args.section,name,v[0],v[-1],args.energy,count,flush=True)
    assert sources()==before


if __name__=='__main__':
    main()
