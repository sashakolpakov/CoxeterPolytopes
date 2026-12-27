"""Hyperbolic distance inequalities on all the edges of a chamber."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from . import compact_angular_groups as gr,compact_angular_model as am,compact_angular_dual as cert
from .compact_distances import O,Z,HALF,root,Row
from .compact_angular_model import down,up,join
DESCRIPTION="research/global_formulation/compact_angular_length.md"


@lru_cache(None)
def logs(x):
    x=Q(x)
    assert x>0
    def local(q):
        w=(q-1)/(q+1)
        assert 0<=w<=Q(1,3)
        a=2*sum((w**i/i for i in range(1,26,2)),Z)
        return a,a+2*w**27/(27*(1-w*w))
    j=0
    while x<1:
        j-=1
        x*=2
    while x>=2:
        j+=1
        x/=2
    a,b=local(x)
    c,d=local(Q(2))
    return cert.floor(a+j*(c if j>=0 else d)),cert.ceil(b+j*(d if j>=0 else c))


@lru_cache(None)
def half_acosh(c,upper=False):
    assert c>=1
    return logs(c+root(c*c-1,upper))[int(upper)]/2


@lru_cache(None)
def atanh(s,upper=True):
    assert 0<s<1
    return logs((1+s)/(1-s))[int(upper)]/2


def prices(c,s):
    f=half_acosh(c)-atanh(s)
    return down(f+s/2),up(f+1/(2*s))


def adjust(l,a):
    assert l>=1 and a>=1
    return half_acosh(l)-half_acosh(a,True) if l<=a else logs(l/a)[0]/2


@lru_cache(None)
def correction(A,h,i):
    q,a=gr.contact(A,h,i)
    v,b=gr.contact(A,i,h)
    assert q==v
    if q>=1:
        return down(logs(q)[0])
    l=q*root(a*b)
    assert l>=1
    bound=adjust(l,a)+adjust(l,b)
    for x in (a,b):
        if q*q*x>=1:
            bound=max(bound,adjust(q*q*x,x))
    return down(bound)


SAMPLE=tuple(Q(i,20) for i in (1,2,3,4,6,8,10,12,14,16,17,18,19))+(Q(49,50),Q(99,100))


def correction_mass(p):
    terms=[]
    for g,(a,A) in enumerate(gr.catalog()):
        S=tuple(range(a+1))
        for i,j in combinations(S,2):
            k=correction(A,i,j)
            if not k:
                continue
            terms.append(k*gr.sumrow(p.V[gr.weight_key(g,J)] for J in gr.walks.subsets(S)
                                       if i not in J and j not in J))
    return gr.sumrow(terms)


def add(p):
    p.registry="edge_distance"
    bins={}
    for (c,T),(m,e) in p.pop.items():
        for i,a in enumerate(am.degrees(T)):
            t=c+a-1
            tag=join(c,T,i)
            x=p.V[join("axis",tag)]
            z=m-x
            w=p.pos("distance",tag)
            if T==am.BIG:
                k=down((O+root(5))/4)
                b=O/(1-k*k)
            else:
                b=cert.Cpair(T)[0][i][i]
            bins.setdefault(t,[]).append(w-down(half_acosh(b))*z)
            for j,s in enumerate(SAMPLE):
                p.ge(join("length_bound",tag,j),up(atanh(s))*z+(x/s-s*m)/2-w)
            p.ge(join("length_half",tag),m/2-w)
    if p.light:
        for t,values in sorted(bins.items()):
            p.ge(join("distance_match",t),gr.sumrow(values))
    else:
        p.ge("distance_match",gr.sumrow(v for a in bins.values() for v in a)-correction_mass(p))


def fill(p,d,F):
    """Use an upper envelope on each measured incidence, then check all rows."""
    for (c,T),(m,e) in p.pop.items():
        for i in range(T[1]):
            tag=join(c,T,i)
            m=d[join("copies",c,T)]
            if not m.sign():
                continue
            x=d[join("axis",tag)]
            h=m/2
            for s in SAMPLE:
                v=(m-x)*up(atanh(s))+(x/s-m*s)/2
                if (v-h).sign()<0:
                    h=v
            assert h.sign()>=0
            d[join("distance",tag)]=h
