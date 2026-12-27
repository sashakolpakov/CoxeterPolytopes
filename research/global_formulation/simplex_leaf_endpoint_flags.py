"""Finite-edge direction costs in a common compact or mixed simplex.

An active class with m>=2 finite and s ideal vertices has m+s>=3.
It owns e=C(m,2) finite edges and contributes (m-2)e compact triangle
corners and s*e one-ideal triangles. Its connected minimal indefinite
core L contains every marked wall. At finite mark x the other mark y
can be an isolated finite direction only if y has sole neighbor x in L.
At most m-1 ordered finite directions permit this: each leaf y permits
only one, and if all finite marks did, a pair of adjacent leaves would
disconnect L from its third mark. Consequently at least (m-1)^2 FF
directions of this class are nonisolated. Since m<=9 and active classes
partition their finite edges, 3T0 <= max m(m-2)/(2(m-1)) U = (63/16) U.

For core orders 6..10 count these leaf candidates on the same classified
core with all finite marks required to have spherical deletions. Any of
the remaining nodes may be ideal. Below order 6 allow m-1 candidates
in every case. At a finite mark x with j actual isolated finite directions
at least C(m-1,2)-C(m-1-j,2) compact corners and s*j one-ideal corners at
x are right. For nonnegative prices u,v the joint cost -j+u*R0+v*R1
is concave in j and achieves its minimum at zero or its local upper
bound. For the low-order outer state concentrating all candidates at one
node minimizes this concave cost for any fixed sum j<=m-1. No triangle
corner or physical FF end is shared across classes. Inactive FF edges
have zero triangle demand and nonnegative resources.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb
import json
from pathlib import Path

from . import conic, isolated_edge_triangles as iso, simplex_endpoint_core_flags as ep
from . import simplex_prism_incidence as prism

BANK="simplex_leaf_endpoint_flags"
SOURCES=tuple(sorted({*iso.SOURCES,*ep.SOURCES,*prism.SOURCES,
                      "research/global_formulation/simplex_leaf_endpoint_flags.py"}))
T=iso.T
SCORES=(F(0),F(1,4),F(1,2),F(3,4),F(1),F(2))
RIGHT_PRICES=((0,0),(F(1,4),0),(F(1,2),0),(0,F(1,2)),(F(1,4),F(1,4)))


@cache
def _states():
    ep.compact._marking_records()
    catalog=json.loads((Path(__file__).resolve().parents[2]/ep.compact.CENSUS).read_bytes())["diagrams"]
    out={(m,s):{(m-1,)} for m in range(2,6) for s in range(6-m) if m+s>=3}
    for core in catalog:
        n=core["order"]
        graph=[set() for _ in range(n)]
        for i,j,_ in core["edges"]:
            graph[i].add(j); graph[j].add(i)
        finite=[i for i,parts in enumerate(core["deletions"]) if all(p["kind"]=="finite" for p in parts)]
        for m in range(2,len(finite)+1):
            for marks in combinations(finite,m):
                counts=tuple(sorted(k for x in marks
                                    if (k:=sum(graph[y]=={x} for y in marks if x!=y))))
                if sum(counts)>m-1:
                    raise ValueError("Connected core invalidates a leaf charge")
                for s in range(max(0,3-m),n-m+1):
                    out.setdefault((m,s),set()).add(counts)
    return out


def _cost(m,s,leaves,u,v):
    return m*(m-1)+sum(min(0,-j+u*(comb(m-1,2)-comb(m-1-j,2))+v*s*j) for j in leaves)


@cache
def _lines(w,u,v):
    points=[(F(min(_cost(m,s,f,u,v) for f in fs),comb(m,2)),m-2+w*s)
            for (m,s),fs in _states().items()]
    lines=set(ep._support_lines(points))
    lines.add((F(0),max(y/x for x,y in points)))
    if min(min(c+s*x-y for x,y in points) for c,s in lines)<0:
        raise ValueError("Uncovered simplex direction charge")
    return sorted(lines)


def _banks(parent):
    finite,_,sf,_=iso.edge.mixed._populations(parent)
    native={slot:sf*t[1]/iso.N**3 for t,slot in finite.items() if t[1]>1}
    removed={name:F(-1) for t in finite if t[1]>1 for name,_,_ in iso._costs(t)}
    low=conic.plus(native,{iso.edge.transport.MASS:F(-1),iso._costs(("A",1))[0][0]:F(1)})
    return prism._ff_edges(parent),{"high_debit":conic.plus(native,removed),"low_remainder":low,"native":native}


def _form(ff,cap,w,u,v,c,s):
    return conic.plus(conic.times(c,ff),conic.times(s,cap),
                      {T[0]:F(-3),T[1]:-w,iso._right(0):s*u,iso._right(1):s*v})


def row(parent,proof):
    w,u,v,c,s=map(F,proof["prices"])
    if min(w,u,v,c,s)<0:
        raise ValueError("Negative leaf price")
    if proof["universal"]:
        if (w,u,v,c,s)!=(0,0,0,0,F(63,16)):
            raise ValueError("Wrong uniform compact leaf ratio")
    elif (c,s) not in _lines(w,u,v):
        raise ValueError("Unknown core support")
    ff,banks=_banks(parent)
    return _form(ff,banks[proof["debit"]],w,u,v,c,s)


def scientific_row_forms(parent):
    """One exact native form per nondominated slope, debit mixed roles once."""
    ff,banks=_banks(parent)
    # The compact-corner coefficient is fixed to -3. Components below
    # are the signed prices of five nonnegative physical populations.
    # Coordinatewise dominated forms follow by adding their nonnegative
    # differences. An equal or sharper core support also covers 63/16.
    supports={(c,s,s*u,s*v,-w) for w in SCORES for u,v in RIGHT_PRICES for c,s in _lines(w,u,v)}
    supports.add((F(0),F(63,16),F(0),F(0),F(0)))
    keep=[a for a in sorted(supports)
          if not any(a!=b and all(x<=y for x,y in zip(b,a)) for b in supports)]
    return {f"core_support_{i}":conic.plus(conic.times(c,ff),conic.times(s,banks["high_debit"]),
                   {T[0]:F(-3),T[1]:mw,iso._right(0):r0,iso._right(1):r1})
            for i,(c,s,r0,r1,mw) in enumerate(keep)}


def row_candidates(parent,point):
    ff,banks=_banks(parent)
    e=conic.value(ff,point)
    t0,t1=point[T[0]],point[T[1]]
    r0,r1=point[iso._right(0)],point[iso._right(1)]
    out=[]
    for rep,cap in banks.items():
        mass=conic.value(cap,point)
        def add(tag,w,u,v,c,s,universal=False):
            form=_form(ff,cap,w,u,v,c,s)
            out.append((BANK+"_"+tag+"_"+rep,form,dict(prices=[w,u,v,c,s],debit=rep,
                        universal=universal,source_slack=conic.value(form,point))))
        add("compact_63_over_16",0,0,0,0,F(63,16),True)
        for w in SCORES:
            choices=[]
            for u,v in RIGHT_PRICES:
                for c,s in _lines(w,u,v):
                    choices.append((c*e+s*(mass+u*r0+v*r1)-3*t0-w*t1,u,v,c,s))
            _,u,v,c,s=min(choices)
            add(f"mix_{w.numerator}_{w.denominator}",w,u,v,c,s)
    return out


def local_checks():
    states=_states()
    if set(states)!={key for key in ep._records()[0] if sum(key)>=3}:
        raise ValueError("Lost a finite/ideal cardinality pair")
    for (m,s),records in states.items():
        if not m<=9 or any(m*(m-1)-sum(f)<(m-1)**2 for f in records):
            raise ValueError("Invalid finite core leaf bound")
        if F(63,16)*(m-1)**2<(m-2)*comb(m,2):
            raise ValueError("Uniform compact incidence ratio failed")
    for m in range(2,10):
        for k in range(m):
            for u in (F(0),F(1,4),F(1)):
                values=[-j+u*(comb(m-1,2)-comb(m-1-j,2)) for j in range(k+1)]
                if min(values)!=min(values[0],values[-1]):
                    raise ValueError("Concave leaf allocation failed")
    return dict(marked_cardinalities=len(states),core_leaf_signatures=sum(map(len,states.values())),
                compact_ratio="63/16",complete_census_sha256=ep.compact.CENSUS_SHA)
