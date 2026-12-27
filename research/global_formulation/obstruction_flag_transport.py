"""Cubical corner-graph transfers in arbitrary ambient dimension.
Taking a facet eliminates a spacelike wall and joins its neighbors.
Division by f2*binom(n,d) makes the transfer coefficient independent of n.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb
from . import conic, cubical_face_counts as cubes, data, tail_visible_obstructions as graphs

DIMENSIONS=range(2,7)
SECTORS=("compact","finite","ideal")

def flag(s,d,h):
    return f"cube_graph_{s}_{d}_{h}"

def visible(host,marks):
    return graphs.canonical(len(marks),graphs.visible_mask(host,marks))

@cache
def copies(kind,rank,affine,d):
    host=data.graph(kind,rank,affine)
    if len(host)<d:
        return {}
    if max(map(len,host))<=2:
        return {visible(host,tuple(range(d))):comb(len(host),d)}
    if kind=="E":
        return dict(Counter(visible(host,s) for s in combinations(range(len(host)),d)))
    fixed=[i for i,v in enumerate(host) if len(v)!=2]
    chain=[i for i,v in enumerate(host) if len(v)==2]
    if sum(len(host[v].intersection(chain)) for v in chain)!=2*max(0,len(chain)-1):
        raise ValueError("Expected one degree-two chain in a classical fork")
    counts=Counter()
    for k in range(min(len(chain),d)+1):
        for chosen in combinations(fixed,d-k):
            counts[visible(host,tuple(chosen)+tuple(chain[:k]))]+=comb(len(chain),k)
    return dict(counts)

@cache
def facet_types(d,h):
    result=Counter()
    for pivot in range(d):
        rest=[i for i in range(d) if i!=pivot]
        mask=0
        for a,b in combinations(range(d-1),2):
            i,j=rest[a],rest[b]
            if h & graphs.edge(i,j) or (h & graphs.edge(i,pivot) and h & graphs.edge(j,pivot)):
                mask |= graphs.edge(a,b)
        result[graphs.canonical(d-1,mask)]+=1
    return dict(result)

def types(s,d):
    finite,ideal=graphs.atlas(d)
    return sorted(ideal if s=="ideal" else finite)

def single(v):
    return {v:F(1)}


def tail_block():
    """Finite LP block on normalized flags, face totals and native supplies."""
    rows,eqs,ports={}, {}, {}
    slots=[]
    for d in DIMENSIONS:
        for s in SECTORS:
            for h in types(s,d):
                v=flag(s,d,h)
                slots.append(v)
                rows["nonnegative_"+v]=single(v)
                if s=="compact":
                    rows["finite_contains_"+v]={flag("finite",d,h):F(1),v:F(-1)}
                elif s=="ideal" or len(graphs.classify(d,h))==1:
                    b=f"native_graph_supply_{s}_{d}_{h}"
                    ports[b]=("supply",s,d,h)
                    rows["native_"+v]={b:F(1),v:F(-1)}
        c,j=f"cubical_compact_count_{d}",f"cubical_noncompact_count_{d}"
        ports[c]=("count",d,0)
        ports[j]=("count",d,1)
        rows[f"nonnegative_noncompact_{d}"]=single(j)
        for family,sectors,areas in (("compact",("compact",),single(c)),
                                     ("all",("finite","ideal"),conic.plus(single(c),single(j)))):
            coords=[(flag(s,d,h),h) for s in sectors for h in types(s,d)]
            eqs[f"vertices_{family}_{d}"]=conic.plus({v:F(1) for v,h in coords},conic.times(-2**d,areas))
            rows[f"axis_crossings_{family}_{d}"]=conic.plus(
                {v:F(h.bit_count()) for v,h in coords if h},conic.times(-comb(d,2)*2**(d-2),areas))
        rows[f"one_ideal_vertex_{d}"]=conic.plus({flag("ideal",d,h):F(1) for h in types("ideal",d)},conic.times(-1,single(j)))
        if d>2:
            for s in SECTORS:
                transfers={k:single(flag(s,d-1,k)) for k in types(s,d-1)}
                for h in types(s,d):
                    for k,m in facet_types(d,h).items():
                        transfers[k][flag(s,d,h)]=F(-m,d)
                for k,row in transfers.items():
                    rows[f"facet_{s}_{d}_{k}"]=row
    right="compact_square_right_corners"
    ports[right]=("squares",)
    eqs["observed_compact_square_right"]={right:F(1),flag("compact",2,0):F(-1)}
    return slots,ports,rows,eqs


def specialize(parent):
    n=cubes.N
    finite,ideal,sf,si=cubes.cube.mixed._populations(parent)
    slots,ports,rows,eqs=tail_block()
    interp={}
    for v,tag in ports.items():
        if tag[0]=="squares":
            right=cubes.cube.status._role_name("quad",0,0,"right")
            interp[v]={right:F(1,comb(n,2))}
        elif tag[0]=="count":
            _,d,i=tag
            interp[v]=conic.times(F(1,comb(n,d)),cubes.counts(d)[i])
        else:
            _,sector,d,h=tag
            affine=sector=="ideal"
            supply={}
            for (kind,r),slot in (ideal if affine else finite).items():
                number=copies(kind,r,affine,d).get(h,0)
                if number:
                    factor=si/F(n*(r+1)) if affine else sf/F(n**3)
                    supply[slot]=number*factor/comb(n,d)
            interp[v]=supply
    def evaluate(row):
        return conic.plus(*(conic.times(a,interp[v] if v in interp else single(v)) for v,a in row.items()))
    return slots,{k:evaluate(row) for k,row in rows.items()},{k:evaluate(row) for k,row in eqs.items()}


def local_checks():
    checked=0
    samples=[("A",8,False),("D",9,False),("A",7,True),("B",8,True),("D",4,True),
             ("D",9,True),("E",6,False),("E",8,True)]
    for kind,r,affine in samples:
        host=data.graph(kind,r,affine)
        for d in DIMENSIONS:
            if len(host)<d:
                continue
            direct=Counter(visible(host,p) for p in combinations(range(len(host)),d))
            if direct!=copies(kind,r,affine,d) or not set(direct)<=set(types("ideal" if affine else "finite",d)):
                raise ValueError("Native flag census failed")
            if d>2:
                for p in combinations(range(len(host)),d):
                    expected=Counter(visible(host,p[:i]+p[i+1:]) for i in range(d))
                    if facet_types(d,visible(host,p))!=expected:
                        raise ValueError("Gram pivot and direct elimination disagree")
                    checked+=1
    for d in DIMENSIONS:
        for n in (57,58,100,1000):
            if comb(n,d)*d!=(n-d+1)*comb(n,d-1):
                raise ValueError("Invalid tail normalization")
    slots,ports,rows,eqs=tail_block()
    return dict(direct_pivot_comparisons=checked,dimensions=list(DIMENSIONS),graph_variables=len(slots),
                ports=len(ports),inequalities=len(rows),equalities=len(eqs))
