"""Optional speed-up of integer geometric row choices, with exact replay."""
from array import array
import ctypes
from functools import lru_cache
from fractions import Fraction as Q
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from compact_wall import S


@lru_cache(1)
def native_choice():
    if not os.getenv('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use a locked scientific batch')
    libflag = '-dynamiclib' if sys.platform=='darwin' else '-shared'
    source = Path(__file__).with_name('compact_active_set.c')
    with tempfile.TemporaryDirectory(prefix='coxeter_row_') as folder:
        dll = Path(folder)/'propose.so'
        subprocess.run([shutil.which('cc'),'-O3','-std=c11','-fPIC',libflag,str(source),
                        '-lm','-o',str(dll)],timeout=30,check=True)
        lib = ctypes.CDLL(str(dll))
    call = lib.active_set
    P = ctypes.c_void_p
    call.argtypes = (P,P,ctypes.c_int,ctypes.c_int,ctypes.c_int,P,ctypes.c_double,ctypes.c_int64)
    call.restype = ctypes.c_int
    return call,lib


def active(D):
    call,lib = native_choice()
    r = D.r
    G = D.dmin
    gram = array('q',(k for row in G for k in row))
    assert gram.itemsize==8
    original = D.estimate
    signs = tuple((tuple(S*int(i==j) for j in range(r)),0) for i in range(r))
    data = {}
    def estimate(rows,steps=28,limit=Q(1)):
        # Merge equal left sides by keeping the largest right side.
        best = dict(signs)
        for v,b in rows:
            if v not in best or b>best[v]:
                best[v] = b
        if not best:
            return Q(0)
        count = len(best)
        vec = array('q')
        try:
            for y,b in best.items():
                if y not in data:
                    if len(data)>=60000:
                        data.clear()
                    assert len(y)==r
                    data[y] = array('q',y)
                vec.extend(data[y])
                vec.append(b)
        except OverflowError:
            return original(rows,steps,limit)
        weights = array('q',[0])*count
        result = call(gram.buffer_info()[0],vec.buffer_info()[0],r,count,steps,
                      weights.buffer_info()[0],float(limit),S)
        if result<0:
            return original(rows,steps,limit)
        # Exact integer certificate. The ordering and precision of the
        # proposal play no part in the inference.
        y = [0]*r
        cost = 0
        for u,(v,b) in zip(weights,best.items(),strict=True):
            if u:
                assert u>=0
                y = [a+u*t for a,t in zip(y,v,strict=True)]
                cost += u*b
        n2 = sum(a*sum(b*t for b,t in zip(row,y)) for a,row in zip(y,G))
        # x.n_i are nonnegative, and G/S dominates the original Gram.
        if cost<=0:
            return Q(0)
        assert n2>=0
        return min(Q(1),Q(S*cost*cost,n2)) if n2 else Q(1)
    return estimate


def regression():
    class Plane:
        r = 2
        dmin = [[S,0],[0,S]]
        estimate = None
    from fractions import Fraction as Q
    result = active(Plane())
    # In two orthogonal directions, the nearest point is (3/10,4/10).
    a = ((S,0),3*S//10)
    b = ((0,S),4*S//10)
    c = ((-S,0),-S//4)
    assert Q(24999,100000)<result([a,b])<=Q(1,4)
    assert result([a])==Q(9,100)
    assert result([a,c])==1
