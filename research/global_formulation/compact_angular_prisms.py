"""The transverse edge when one of its endpoint legs vanishes.

A prism is detected by two triangles on opposite sides of the
same quadrilateral, with the same additional released wall.
No ambient vertex forest or face list is searched.
"""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_angular_alignment as align,compact_angular_section as sec
from . import compact_angular_shared as sh,compact_angular_legs as leg
from . import compact_angular_conjugates as alg,compact_angular_extension as ex
from . import compact_angular_completion as comp,compact_angular_model as am
from . import compact_angular_slots as slot,compact_angular_separators as path
from . import compact_angular_sizes as kind
from .compact_angular_conjugates import ZERO,ONE,add,sub,prod,scale,div,sign,C
from .compact_angular_legs import compare,square

DESCRIPTION="research/global_formulation/compact_angular_prisms.md"


@lru_cache(None)
def roots(r):
    """All possible perpendicular end components within the remaining rank."""
    D=set()
    for U in ex.components(r):
        for label in ((5,6) if U==am.BIG else (5,)):
            Y=alg.dual(sh.graph(U,label))
            for i in range(U[1]):
                b=Y[i][i]
                rest=tuple(sorted(align.plain((U,label,0,()),i)))
                D.add((b,rest))
    return sorted(D)


@lru_cache(75000)
def zero(n,B,L):
    """All possible exchanges to a zero leg. Label -2 is a conservative tail."""
    alpha,a,k2,d,X,U=L
    r=n-sum(c[0][1] for c in B)
    F=[]
    for (T,b,marks,ties),x in X:
        if not x:
            continue
        D=alg.dual(sh.graph(T,b))
        for i in range(T[1]):
            F.append((D[i][i],prod(C[x[1]],D[i][x[0]]),ZERO,marks>>i&1))
    F=tuple(F)
    assert sum(c[0][1] for c,x in X)==n-r and r>0 and sign(alpha)>0
    obs=set()
    for b,W in roots(r):
        t=div(k2,b)
        for q,_,h,J in align.match(U,W,True):
            if h>=r:
                continue
            m=align.cosine(scale(q,-1),t)
            if m<0:
                continue
            c=align.triangles(t,ZERO,a,b,F+J)
            if c and (m or c==1):
                obs.add((m,c))
    # A dihedral with label >=7 may be used. Its root contacts
    # a single isolated retaining wall. For a zero label (orthogonal)
    # the overlap would itself have to be at least cos(pi/7)/2.
    # In either case k2 sin^2(pi/7)>=cos^2(pi/7)/4.
    if r>=2 and compare(scale(k2,4),alg.vec(Q(1)))>=0:
        # sin(pi/7) < 22/49, so 4 k2 >= (49/22)^2 - 1.
        if compare(scale(k2,4),alg.vec(Q(49,22)**2-1))>=0:
            obs.update((-2,k) for k in range(1,5))
    return tuple(sorted(obs))


@lru_cache(None)
def lambert(s,k,j):
    """Candidate positive corners on an unbonded three-right-angle polygon."""
    x=leg.label(s)[k]
    T,b,marks,ties=x
    A=sh.graph(T,b)
    assert not marks>>j&1
    labels=dict(ties)
    D=am.paths(T)
    out=[]
    for i in range(T[1]):
        if not marks>>i&1 or D[i][j]<2:
            continue
        W=path.path(T,i,j)
        # No member of the component toward j after erasing i may
        # be touched by h. Otherwise the adjacent corner is acute.
        if any(D[i][u]==D[W[1]][u]+1 for u in labels):
            continue
        mask=[int(marks>>u&1) for u in W[1:-1]]
        assert mask==sorted(mask,reverse=True)
        cnt=sum(mask)
        if not cnt:
            continue
        k2=alg.dual(A)
        u=div(s[1],leg.differences(x)[1][i])
        v=div(leg.differences(x)[1][j],s[1])
        assert prod(u,v)==div(square(k2[i][j]),prod(k2[i][i],k2[j][j]))
        out.append((i,D[i][j],cnt,labels.get(i,2)))
    return tuple(out)


@lru_cache(None)
def zero_catalog(n):
    result=defaultdict(list)
    for s in sh.catalog(n):
        if slot.eligible(s):
            B=leg.observation(s)[0]
            rank=n-sum(x[0][1] for x in B)
            if rank>0:
                result[B].append((s,rank))
    return dict(result)


def eligible(n):
    book=zero_catalog(n)
    for B,views in align.views(n).items():
        for L,rows in views.items():
            group=[(s,k,j) for s,k,j in rows if slot.eligible(s)]
            if not group:
                continue
            opts=zero(n,B,L) if B in book else ()
            for s,k,j in group:
                yield B,L,s,k,j,opts


def domain(n):
    count=Counter()
    charged=Counter()
    options=set()
    for B,L,s,k,j,opts in eligible(n):
        count["positive_views"]+=1
        count["zero_possible"]+=int(bool(opts))
        count["tail_only"]+=int(bool(opts) and all(m==-2 for m,c in opts))
        for i,d,r,m in lambert(s,k,j):
            count["first_corners"]+=1
            count["with_partner"]+=int(bool(opts))
            # The other group must contain j and the remaining interior nodes.
            ok=[(z,c) for z,c in opts if c>=d-r]
            if not ok:
                continue
            count["with_required_marks"]+=1
            charged[d]+=r
            options.update(ok)
    return dict(dimension=n,counts=dict(count),charge_capacity=dict(charged),pairs=sorted(options))


def measured(fixture):
    """Every transversal in the measured example and all its Lambert charges."""
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    tables={(g,U):P for g,U,P in comp.completions(8)}
    ts=ex.components(8)
    lookup={}
    def label(i,j):
        u=leg.to_field(-G[i][j]/2)
        if compare(u,ONE)>0:
            return 0
        v,=[m for m,y in C.items() if y==u]
        return v
    for g,U,S,R in comp.measured_sides(G,V):
        for h,star in sh.projected_group(8,g,U,tables[g,U]):
            p,=[p for p,I in enumerate(V) if set(I)==(set(S)|set(R))-{S[h]}]
            s=sh.signature(g,U,h,star)
            assert slot.eligible(s)
            lookup[p,S[h]]=s
    edge={}
    groups=defaultdict(set)
    loc={}
    polygons=defaultdict(list)
    for p,I in enumerate(V):
        x=am.match_components(I,G,ts)
        for d,(T,E) in enumerate(x):
            for a,i in enumerate(E):
                loc[p,i]=(d,T,E,a)
        for i in I:
            q,=[q for q,J in enumerate(V) if q!=p and set(I)-{i}<=set(J)]
            w,=set(V[q])-set(I)
            edge[p,i]=(q,w)
            groups[p,w].add(i)
        for i,j in combinations(I,2):
            d,T,E,a=loc[p,i]
            l,_,_,b=loc[p,j]
            route=tuple(E[k] for k in path.path(T,a,b)[1:-1]) if d==l else ()
            polygons[tuple(sorted(set(I)-{i,j}))].append((p,i,j,route))
    def axis(p,h,j):
        s=lookup[p,h]
        _,T,E,a=loc[p,j]
        ties=tuple((r,label(h,i)) for r,i in enumerate(E) if G[h][i]!=0)
        if not ties:
            return None
        marks=[r for r,i in enumerate(E) if edge[p,i][1]==h]
        cell=sh.code(T,5,marks,ties)
        k=leg.label(s).index(cell)
        f=next(r for r in sh.sym(T) if sum(1<<r[i] for i in marks)==cell[2]
               and tuple(sorted((r[i],m) for i,m in ties))==cell[3])
        return s,k,f[a],{i:f[b] for b,i in enumerate(E)}
    counts=Counter()
    for (p,h),s in lookup.items():
        for j in V[p]:
            q,w=edge[p,j]
            if w==h:
                continue
            x=axis(p,h,j)
            if x is None or (q,h) not in lookup or axis(q,h,w) is not None:
                continue
            _,k,t,_=x
            B,L=align.view(s,k,t)
            assert B==leg.observation(lookup[q,h])[0]
            assert (label(j,w),len(groups[p,w])) in zero(8,B,L)
            assert groups[p,h]<=groups[q,h]
            assert B in zero_catalog(8)
            counts["zero_returns"]+=1
            counts["multi_crossings"]+=len(groups[p,w])>1
    for R,corners in polygons.items():
        if len(corners)!=4:
            continue
        classes=set()
        for p,i,j,W in corners:
            for a,b in ((i,j),(j,i)):
                _,h=edge[p,a]
                q,w=edge[p,b]
                if (p,h) not in lookup or (q,h) not in lookup:
                    continue
                marks=groups[p,h]&groups[q,h]
                assert a in marks
                for r in marks-{a}:
                    D=set(R)-{r}
                    assert sum(D<=set(I) for I in V)==6
                    classes.add((R,r))
        counts["prism_incidences"]+=len(classes)
        if any(label(i,j)!=2 for p,i,j,W in corners):
            continue
        positive=[row for row in corners if row[3]]
        assert positive
        shared=set.intersection(*(set(W) for p,i,j,W in positive))
        assert all((R,r) in classes for r in shared)
        if len(positive)!=1:
            continue
        counts["lambert"]+=1
        p,i,j,W=positive[0]
        paid=0
        for a,b in ((i,j),(j,i)):
            q,w=edge[p,b]
            _,h=edge[p,a]
            contrib=len(groups[p,h]&set(W))
            if not contrib:
                continue
            s,k,t,f=axis(p,h,b)
            assert (q,h) in lookup and axis(q,h,w) is None
            assert (f[a],len(W)+1,contrib,label(h,a)) in lambert(s,k,t)
            assert len(groups[p,w])>=len(W)+1-contrib
            paid+=contrib
        assert paid==len(W)
        counts["lambert_path_nodes"]+=paid
    assert counts["lambert"]==102 and counts["prism_incidences"]%3==0
    return dict(counts)
