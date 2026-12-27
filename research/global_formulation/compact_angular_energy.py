"""Explicit quadratic supports and a rank recurrence with one shared energy.

No numerical optimization. Floating point proposes a scalar, and each such
scalar is checked by an exact rational congruence.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import isqrt,comb,sqrt
import numpy as np
from . import compact_angular_flag as old,compact_angular_model as am,compact_angular_dual as cert
from . import compact_distances as base,data,conic
from .compact_distances import O,Z,HALF,code
DESCRIPTION="research/global_formulation/compact_angular_energy.md"
D=10**7
R=10**5


def minor(B,C):
    # An exact lower endpoint in B >= k C, C positive definite.
    c=np.array(C,dtype=float)
    b=np.array(B,dtype=float)
    r=np.linalg.inv(np.linalg.cholesky(c))
    trial=float(np.linalg.eigvalsh(r@b@r.T)[0])
    v=Q(int(trial*D)-2,D)
    n=len(B)
    for step in range(9):
        try:
            piv=conic.psd_pivots([[B[i][j]-v*C[i][j] for i in range(n)] for j in range(n)])
            assert len(piv)==n
            return v
        except ValueError:
            v-=Q(1<<step,D)
    raise ArithmeticError("unverified eigenvalue proposal")


@lru_cache(None)
def cap(T):
    """A rational majorant for the largest summed squared dual height per unit energy."""
    C,U=cert.Cpair(T)
    assert C==U
    n=T[1]
    W=[[-sum((C[h][i]*C[h][j]/C[h][h] for h in range(n)),Z)
        for i in range(n)] for j in range(n)]
    return min(n*O,-minor(W,C))


@lru_cache(None)
def marks(T,m):
    f=Q(m,8)
    n=T[1]
    C,U=cert.Cpair(T)
    assert C==U
    # Propose a direction by heights proportional to the inverse dual lengths.
    w=[1/sqrt(C[i][i]) for i in range(n)]
    z=[sum(float(a)*b for a,b in zip(row,w,strict=True)) for row in C]
    scale=sqrt(float(f)/sum(a*b for a,b in zip(w,z,strict=True)))
    y=[scale*z[i]/sqrt(C[i][i]) for i in range(n)]
    out={}
    for i,j in combinations(range(n),2):
        k=float(C[i][j])/sqrt(C[i][i]*C[j][j])
        x,t=y[i],y[j]
        p=(x*x+t*t-2*k*x*t)/(1-k*k)
        d=(1-k-(x-t)**2)/(1+k)
        out[i,j]=Q(max(1,round(1000*sqrt(max(1-p,1e-6)/max(d,1e-6)))),1000)
    return out


@lru_cache(None)
def intrinsic(T,t,conn):
    C,U=cert.Cpair(T)
    assert C==U
    laws=[]
    for m in range(9):
        u=marks(T,m)
        A,B=cert.population(T,u,O,lambda i,j,e:old.charge(e,t,conn))
        b=minor(B,C)
        laws.append((A,b))
    return laws


@lru_cache(None)
def angles(t):
    # Grid is fixed. Rounding enclosures are independent of all height choices.
    rows=[]
    for j in range(5,21):
        a,b=old.right(Q(j,20),t)
        rows.append((a*D//1,-(-b*D//1)))
    return tuple(rows)


def cross(rows,x,y):
    # Upper bounds x,y for R times the separate mean squares. Use these
    # in the mixed term and where the coefficient of the first term allows.
    xy=isqrt(x*y)
    xy+=int(xy*xy<x*y)
    return max(a*(max(0,R-x-y) if a>=0 else R)-2*b*xy for a,b in rows)//R


def intervals(T,t,conn,K):
    laws=intrinsic(T,t,conn)
    def val(i,f):
        a,b=f
        return a+(b-a)*i/K
    return [max((min(val(i,line),val(i+1,line))*D//1 for line in laws)) for i in range(K)]


def worst(n,t,K,trace=False):
    types=am.scope(n,True)[2]
    conn=am.scope(n,True)[1]
    # Add components in order of nondecreasing upper bound on their total
    # dual energy. Unbounded multiplicities use the ascending rank loop.
    previous=[max([cap(T) for T in types if T[1]<=m],default=Z) for m in range(n+1)]
    rows=angles(t)
    inf=10**30
    M=[[inf]*K for _ in range(n+1)]
    records=[[None]*K for _ in range(n+1)]
    M[0][0]=0
    for T in sorted(types,key=lambda v:(cap(v),v)):
        r=T[1]
        local=intervals(T,t,False,K)
        c=cap(T)
        vx=[-(-c*(i+1)*R//(K*r)) for i in range(K)]
        for m in range(n-r+1):
            limit=min(previous[m],c)
            vy=[-(-limit*(j+1)*R//(K*max(m,1))) for j in range(K)]
            for j,prior in enumerate(M[m]):
                if prior==inf:
                    continue
                for i in range(K-j):
                    b=prior+local[i]+(r*m*cross(rows,vx[i],vy[j]) if m else 0)
                    # Adding two adjacent grid intervals can cross one grid line.
                    for k in ((i+j,i+j+1) if m and i+j+1<K else (i+j,)):
                        if M[m+r][k]>b:
                            M[m+r][k]=b
                            if trace:
                                records[m+r][k]=(records[m][j] or [])+[(code(T),i,j,k,b)]
    score=min(M[n])
    whole={code(T):min(intervals(T,t,True,K)) for T in conn}
    return dict(n=n,price=t,scale=D,mesh=K,disconnected=score,connected=whole,
          all_positive=min(score,*whole.values())>0,
          diagnostic_trace=records[n][M[n].index(score)] if trace else [],
          recurrence=M if trace else None)
