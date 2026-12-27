"""A direct nonnegative combination for the parabolic energy on a tail."""
from array import array
from functools import lru_cache
from fractions import Fraction as Q
import ctypes
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from compact_wall import O,Z,S
from compact_face_exit import EndSplit


@lru_cache(1)
def choose():
    if not os.getenv('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use the scientific batch with assertions')
    flag = '-dynamiclib' if sys.platform=='darwin' else '-shared'
    src = Path(__file__).with_suffix('.c')
    with tempfile.TemporaryDirectory(prefix='coxeter_tail_') as directory:
        target = Path(directory)/'select.so'
        subprocess.run([shutil.which('cc'),'-O3','-std=c11','-fPIC',flag,str(src),
                        '-lm','-o',str(target)],timeout=30,check=True)
        lib = ctypes.CDLL(str(target))
    f = lib.select_tail
    ptr,integer,real = ctypes.c_void_p,ctypes.c_int,ctypes.c_double
    f.argtypes = (ptr,integer,integer,integer,ptr,real,real,real)
    f.restype = ctypes.c_int
    return f,lib


def certifies(rows,weights,k,L,t):
    """A positive answer always checks the exact sum on the input rows."""
    assert len(rows)==len(weights) and rows
    A = [0]*len(rows[0][0])
    c = 0
    for a,(v,b) in zip(weights,rows,strict=True):
        if a:
            assert a>0
            A = [x+a*y for x,y in zip(A,v,strict=True)]
            c += a*b
    m,*w = A
    return m>0 and 2*L*c*m-L**2*sum(a*a for a in w)>=(2*t+k*L**2)*m*m


class Tail(EndSplit):
    def additional(self,native):
        if self.left:
            return super().additional(native)
        f,lib = choose()
        L,t,k = self.L,self.p,self.k
        test = float(2*t+k*L**2)
        D = self.r-k
        cache = {}
        # Include positivity and ordering of the old normal products.
        old = tuple((tuple(S*int(i==j) for j in self.old),0) for i in self.old)
        def support(rows,steps):
            best = {}
            for item in (*rows,*old):
                v,b = self.transform(item)
                if v not in best or b>best[v]:
                    best[v] = b
            items = list(best.items())
            v = array('q')
            assert v.itemsize==8
            try:
                for a,b in items:
                    if a not in cache:
                        if len(cache)>60000:
                            cache.clear()
                        assert len(a)==D+1
                        cache[a] = array('q',a)
                    v.extend(cache[a])
                    v.append(b)
            except OverflowError:
                return False
            weights = array('q',[0])*len(items)
            ok = f(v.buffer_info()[0],len(items),D,steps,weights.buffer_info()[0],float(L),test,S)
            return ok and certifies(items,weights,k,L,t)
        def bound(rows,steps=28,limit=O):
            self.stats[0] += 1
            rows = tuple(rows)
            price = native(rows,steps,limit)
            if price>=min(self.E,limit):
                return price
            self.stats[1] += 1
            if support(rows,min(steps,240)):
                self.stats[2] += 1
                return self.E
            return price
        return bound
