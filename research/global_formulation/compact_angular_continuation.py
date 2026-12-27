"""Transfer a marked group across each edge of a second group.

Only the contacts, rooted components of the changed marks and the
reverse requirements of the same transverse edge enter the recurrence.
"""
from functools import lru_cache
from itertools import combinations,product
from collections import Counter,defaultdict
from fractions import Fraction as Q
from . import compact_angular_alignment as align,compact_angular_prisms as prism
from . import compact_angular_shared as sh,compact_angular_slots as slot
from . import compact_angular_section as sec,compact_angular_legs as leg
from . import compact_angular_conjugates as alg,compact_angular_network as net
from . import compact_angular_completion as comp,compact_angular_groups as gr
from . import compact_angular_extension as ex,compact_angular_model as am
from .compact_angular_conjugates import ZERO,ONE,sub,add,prod,div,sign,scale
from .compact_angular_legs import compare,square
DESCRIPTION="research/global_formulation/compact_angular_continuation.md"


@lru_cache(200000)
def field_rate(d,e):
    """Only a field value is used in exact contact records."""
    if d==ZERO:
        return e
    if e==ZERO:
        return d
    a=prod(d,e)
    h=alg.square_root(a)
    if h is None:
        return None
    return div(add(add(d,e),scale(h,2)),square(add(ONE,h)))


@lru_cache(180000)
def hit(d,c,u):
    """Compare the total squared speed to the escape speed U(d,c)."""
    # u(1+dc)-d-c + (2u-2) sqrt(dc)
    t=prod(d,c)
    if t==ZERO:
        return compare(u,add(d,c))
    return align.radical(sub(prod(u,add(ONE,t)),add(d,c)),scale(sub(u,ONE),2),t)


@lru_cache(None)
def shape(T,b,i):
    """Untouched by orientation choices. Branches left on removing root i."""
    return tuple(sorted(sh.code(U,r,(),(x,)) for (U,r,m,links),x in align.plain((T,b,0,()),i)))


def axes(s):
    """Record the old and new components rooted at the exchanged walls."""
    rows=leg.label(s)
    for k,(T,b,mask,Y) in enumerate(rows):
        for j in net.active_bits(mask):
            new=leg.erase(rows,k,j)
            # After deletion each remaining component has at most one contact.
            assert all(len(ties)==1 for U,v,w,ties in new)
            u=div(s[1],leg.differences(rows[k])[1][j])
            yield u,dict(Y).get(j,2),shape(T,b,j),new


@lru_cache(None)
def records(n):
    """Only possible opposite observations, retaining the root at the transversal."""
    R=defaultdict(set)
    first=defaultdict(list)
    for s in sh.catalog(n):
        if not slot.eligible(s):
            continue
        for k,j,count in sec.positions(n,s):
            if k<0:
                B=leg.observation(s)[0]
                x=(),ZERO,(),2
            else:
                B,L=align.view(s,k,j)
                T,b,m,Y=leg.label(s)[k]
                x=L,L[3],shape(T,b,j),dict(Y).get(j,2)
            R[B].add((*x,s))
            first[s].append((B,*x,count))
    return {k:tuple(sorted(L)) for k,L in R.items()},dict(first)


@lru_cache(50000)
def answers(n,B,L,d):
    """All receiving records when the crossing speed belongs to the field."""
    rows=defaultdict(set)
    for W,e,mark,m,s in records(n)[0].get(B,()):
        if not (L or W):
            continue
        v=field_rate(d,e)
        if v is None:
            continue
        if not L or not W:
            common=s[0] if not L else sum(c[2].bit_count() for c,x in L[4])
            labels=((t,c,common) for t,c in prism.zero(n,B,L or W))
        else:
            labels=align.labels(n,B,L,W)
        for name,count,h in labels:
            rows[v].add((name,count,mark,m,h,s))
    return {u:tuple(sorted(D)) for u,D in rows.items()}


@lru_cache(300000)
def reaches(P,d,u,label):
    """Necessary direct-contact cost at the reverse root."""
    w=div(d,u)
    c=alg.C2[label] if label else ONE
    x=compare(P,c) if w==ZERO else align.radical(sub(prod(P,add(ONE,w)),c),scale(P,-2),w)
    return x>=0 if label else x>0


@lru_cache(50000)
def first_base(B):
    g,V=leg.profile(B)
    return sub(ONE,div(g,V[0]))


@lru_cache(None)
def reverse_edges(n):
    out=defaultdict(set)
    for g,U,P in comp.completions(n):
        records0={h:sh.signature(g,U,h,star) for h,star in sh.projected_group(n,g,U,P)}
        if not records0:
            continue
        assert len(records0)==len(U)
        if not all(slot.eligible(s) for s in records0.values()):
            continue
        A=gr.catalog()[g][1]
        D=sec.ret.secants(U)
        for h,t in records0.items():
            for j,v in records0.items():
                if h==j:
                    continue
                u=sub(ONE,D[h][j])
                out[t,u,A[h][j]].add(v)
    return {k:tuple(sorted(S)) for k,S in out.items()}


@lru_cache(80000)
def continuations(n,t,axis):
    u,label,mark,other=axis
    x=u,label,other,mark
    return tuple(v for v in reverse_edges(n).get((t,u,label),()) if x in axes(v))


def echo(n,id0,prior):
    if id0 in prior:
        return prior[id0]
    s,t,m=id0
    return s[0]+t[0]<=n and bool(sh.options(n,s[1:],t[1:])>>m&1)


def ordered(s,t,m):
    return (s,t,m) if s<=t else (t,s,m)


def given(W,k,prior,n):
    return {a for mask,a,require in W if mask>>k&1 and
            (not require or any(echo(n,x,prior) for x in require))}


def filter_pair(n,both,k,prior):
    def options(F):
        counts={0}
        for visit in F:
            values=given(visit,k,prior,n)
            counts={a+h for a in counts for h in values}
        return counts if k else counts&{0}
    return options(both[0])&options(both[1])


def stage(n,items):
    active={}
    stats=Counter()
    table={}
    for i,s in enumerate(items):
        for t in items[i:]:
            stats["pairs"]+=1
            if s[0]+t[0]>n:
                continue
            m=sh.options(n,s[1:],t[1:])
            if not m:
                continue
            stats["eligible"]+=1
            D=required(n,s,t,m)
            E=required(n,t,s,m)
            if not D or not E:
                stats["removed_directly"]+=1
            else:
                table[s,t]=D,E
            for b in net.active_bits(m):
                active[ordered(s,t,b)]=bool(D and E)
    history=[]
    while True:
        before=active.copy()
        keep={}
        for (s,t),both in table.items():
            m=sh.options(n,s[1:],t[1:])
            allowed=[]
            for b in net.active_bits(m):
                idx=ordered(s,t,b)
                if not before[idx]:
                    continue
                values=filter_pair(n,both,b,before)
                if not values:
                    active[idx]=False
                else:
                    allowed.append((b,tuple(sorted(values))))
            if allowed:
                keep[s,t]=tuple(allowed)
        history.append(sum(active.values()))
        if before==active:
            break
    stats["kept"]=len(keep)
    stats["removed"]=stats["eligible"]-len(keep)
    stats["label_counts"]=history
    for (s,t),labels in keep.items():
        stats["dotted_only"]+=labels[0][0]==0 and len(labels)==1
        stats["forced_quad"]+=all(min(q)>0 for m,q in labels)
        stats["no_quad"]+=all(max(q)==0 for m,q in labels)
        stats["parameter_forced"]+=sum(len(q) for m,q in labels)==1
        stats["forced_return"]+=any(all(r for m,h,r in w) for D in table[s,t] for w in D)
    return keep,dict(stats)


@lru_cache(None)
def closed(n,key):
    items=tuple(sorted(pools(n)[key]))
    result,stats=stage(n,items)
    return items,result,stats


def candidates(n,s,t,axis,mask):
    """Mandatory receiver when the edge is too short to lose the first group."""
    u,label,mark,other=axis
    back=continuations(n,t,axis)
    if not back:
        return ()
    best=set()
    for B,L,d,tag,m,count in records(n)[1][s]:
        if L and tag!=mark or compare(u,d)<0:
            continue
        if hit(d,leg.bound(n,B)[1],u)>=0:
            # The unobserved case here has at most one common marked direction.
            numbers=sum(1<<m for m in net.active_bits(mask) if reaches(prod(s[1],t[1]),d,u,m))
            if numbers:
                if hit(d,first_base(B),u)>=0:
                    best.add((numbers,0,()))
                if numbers&~1:
                    # A forced mark outside the first class can
                    # also give no common mark.
                    best.add((numbers&~1,0,()))
                    best.add((numbers&~1,1,()))
        if not (mask&~1):
            continue
        for name,c,v,x,h,r in answers(n,B,L,d).get(u,()):
            if c!=t[0] or name not in (-2,label) or not mask>>x&1:
                continue
            if not v:
                # The opposite is on an untouched component.
                if sum(D[1] for D,z,y,m0 in B)+1+sum(D[1] for D,z,y,m0 in other)>n:
                    continue
            elif v!=other:
                continue
            need=tuple(sorted(ordered(r,v,m) for v in back))
            if any(echo(n,alt,{}) for alt in need):
                best.add((1<<x,h,need))
    return tuple(sorted(best))


def required(n,s,t,mask):
    """At a crossing leading to a dotted pair no quadrilateral is possible."""
    out=[]
    for axis in axes(t):
        W=candidates(n,s,t,axis,mask)
        if not W:
            return ()
        out.append(W)
    return tuple(out)


def admissible(n,s,t):
    if s[0]+t[0]>n:
        return None
    m=sh.options(n,s[1:],t[1:])
    if not m:
        return None
    D=required(n,s,t,m)
    E=required(n,t,s,m)
    if not D or not E:
        return False
    P=[]
    for b in net.active_bits(m):
        Qs=filter_pair(n,(D,E),b,{})
        if Qs:
            P.append((b,tuple(sorted(Qs))))
    return (tuple(P),D,E) if P else False


def pools(n):
    active=tuple(sorted(records(n)[1]))
    sets={}
    large=[s for s in active if s[0]>=3]
    near=[s for s in active if alg.rational(s[1],1)<=0]
    sets["three"]=large
    sets["near"]=near
    return sets


def domain(n):
    return dict(dimension=n,counts={k:closed(n,k)[2] for k in pools(n)})


def measured(fixture):
    """Check both oriented crossings of every pair of recorded groups."""
    sample=fixture.example()
    F,_,dot,walls,G,V,rays,norms,actual=sample
    tables={(g,U):P for g,U,P in comp.completions(8)}
    lookup=defaultdict(dict)
    for g,U,S,R in comp.measured_sides(G,V):
        for h,star in sh.projected_group(8,g,U,tables[g,U]):
            v,=[v for v,I in enumerate(V) if set(I)==(set(S)|set(R))-{S[h]}]
            s=sh.signature(g,U,h,star)
            assert slot.eligible(s)
            lookup[v][S[h]]=s
    def label(i,j):
        x=leg.to_field(-G[i][j]/2)
        if compare(x,ONE)>0:
            return 0
        v,=[m for m,y in alg.C.items() if y==x]
        return v
    ends={}
    for p,I in enumerate(V):
        for j in I:
            q,=[q for q,J in enumerate(V) if p!=q and set(I)-{j}<=set(J)]
            w,=set(V[q])-set(I)
            k=dot(rays[p],rays[q])
            u=leg.to_field(1-norms[p]*norms[q]/(k*k))
            ends[p,j]=q,w,u
    def marks(p,w):
        return {j for j in V[p] if ends[p,j][1]==w}
    logs=[]
    stats=Counter()
    for p,data in lookup.items():
        for h,w in combinations(data,2):
            mark=label(h,w)
            s,t=data[h],data[w]
            D=admissible(8,s,t)
            assert D,(p,h,w,mark,s,t,[bool(required(8,x,y,sh.options(8,x[1:],y[1:]))) for x,y in ((s,t),(t,s))])
            M,A,B=D
            num=[]
            for x,y,first,second,options in ((h,w,s,t,A),(w,h,t,s,B)):
                count=0
                acts=list(axes(second))
                for j in marks(p,y):
                    q,r,u=ends[p,j]
                    assert r==y
                    c=len(marks(p,x)&marks(q,x))
                    count+=c
                    rec=lookup[q].get(x,())
                    rev=lookup[q][j]
                    needed=ordered(rec,rev,label(x,j)) if rec else None
                    assert any(a==u and b==label(j,y) and
                             any(m>>mark&1 and i==c and (needed in z if rec else not z) for m,i,z in opt)
                             for (a,b,l,v),opt in zip(acts,options,strict=True)),(p,x,y,j,mark,c,rec)
                    stats["crossings"]+=1
                    stats["reverse_observed"]+=int(bool(rec))
                    stats["quad_marks"]+=c
                num.append(count)
            assert num[0]==num[1] and num[0] in dict(M)[mark]
            for key,rows in pools(8).items():
                if s in rows and t in rows:
                    _,active,_=closed(8,key)
                    logs.append((num[0],active,min(s,t),max(s,t),mark))
                    stats["fixed_"+key]+=1
            stats["pairs"]+=1
            stats["meeting"]+=int(mark>0)
    for m,L,s,t,k in logs:
        assert m in dict(L[s,t])[k]
    assert stats["pairs"] and stats["reverse_observed"]
    return dict(stats)


def symbolic():
    d,e=alg.vec(Q(1,9)),alg.vec(Q(1,4))
    u=field_rate(d,e)
    assert u==alg.vec(Q(25,49)) and hit(d,e,u)==0
    assert hit(d,e,d)<0 and hit(d,e,ONE)>0
    assert field_rate(alg.vec(Q(1,7)),e) is None
    assert reaches(ONE,ZERO,d,3) and not reaches(ONE,ZERO,d,0)
    assert reaches(alg.vec(2),ZERO,d,0) and not reaches(ONE,d,d,3)
    assert reaches(alg.vec(Q(1,4)),ZERO,d,3)
    assert hit(ZERO,d,d)==hit(d,ZERO,d)==0
    return dict(synthetic_checks=11)
