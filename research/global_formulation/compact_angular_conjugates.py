"""Exact height classes of entering walls at a general compact vertex."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import gcd,isqrt,lcm
from . import compact_angular_common as cm,compact_angular_completion as comp
from . import compact_angular_strips as strip,compact_angular_matching as mat
from . import compact_angular_directions as dr,compact_angular_model as am
from . import compact_angular_incidence as mark
from .compact_distances import O,Z
DESCRIPTION="research/global_formulation/compact_angular_conjugates.md"
D=(1,2,3,6,5,10,15,30)
DIM=8


# A vector in the basis sqrt(D[k]), with one positive denominator in slot 0.
def pack(a,d=1):
    assert d and len(a)==DIM
    f=gcd(*a,d)*(1 if d>0 else -1)
    return (d//f,*(i//f for i in a))


def vec(q=0):
    q=Q(q)
    return (q.denominator,q.numerator,0,0,0,0,0,0,0)


ZERO,ONE=vec(),vec(1)


def scale(a,c,d=1):
    return pack([c*i for i in a[1:]],d*a[0])


def add(a,b):
    if a==ZERO:
        return b
    if b==ZERO:
        return a
    s,t=b[0],a[0]
    return pack([s*x+t*y for x,y in zip(a[1:],b[1:],strict=True)],s*t)


def sub(a,b):
    return add(a,scale(b,-1))


def prod(a,b):
    if a==ONE or b==ZERO:
        return b
    if b==ONE or a==ZERO:
        return a
    c=[0]*DIM
    for i,x in enumerate(a[1:]):
        if x:
            for j,y in enumerate(b[1:]):
                if y:
                    c[i^j]+=D[i&j]*x*y
    return pack(c,a[0]*b[0])


def conj(a,s):
    return (a[0],*(v*(-1 if (s&i).bit_count()%2 else 1) for i,v in enumerate(a[1:])))


def lowpart(a,b):
    return pack([x if i&b==0 else 0 for i,x in enumerate(a[1:])],a[0])


@lru_cache(50000)
def recip(a):
    assert a!=ZERO
    b=ONE
    u=a
    for mask in (4,2,1):
        v=conj(u,mask)
        if v!=u:
            b=prod(b,v)
            u=prod(u,v)
    assert not any(u[2:]) and u[1]
    return scale(b,u[0],u[1])


def div(a,b):
    return prod(a,recip(b))


@lru_cache(100000)
def sign(a):
    if a==ZERO:
        return 0
    if all(i>=0 for i in a[1:]):
        return 1
    if all(i<=0 for i in a[1:]):
        return -1
    b=next(b for b in (4,2,1) if conj(a,b)!=a)
    x=lowpart(a,b)
    y=sub(a,x)
    sx=sign(x)
    # Removing the positive radical before recursing strictly lowers the field.
    v=pack([int(i&b==0)*a[(i|b)+1] for i in range(DIM)],a[0])
    sy=sign(v)
    if not sx or sx==sy:
        return sy
    return sx*sign(prod(a,conj(a,b)))


@lru_cache(60000)
def square_root(a,r=4):
    """The nonnegative square root in the named subfield, or None."""
    if sign(a)<0:
        return None
    if not r:
        assert not any(a[2:])
        x=isqrt(a[0])
        y=isqrt(a[1])
        return vec(Q(y,x)) if x*x==a[0] and y*y==a[1] else None
    b=conj(a,r)
    if a==b:
        x=square_root(a,r>>1)
        if x is not None:
            return x
        y=square_root(scale(a,1,D[r]),r>>1)
        if y is None:
            return None
        return pack([y[(i^r)+1] for i in range(DIM)],y[0])
    z=square_root(prod(a,b),r>>1)
    if z is None:
        return None
    c=lowpart(a,r)
    for d in (1,-1):
        x=square_root(scale(add(c,scale(z,d)),1,2),r>>1)
        if x and x!=ZERO:
            w=add(x,div(sub(a,c),scale(x,2)))
            assert prod(w,w)==a
            return scale(w,sign(w))
    return None


C={2:ZERO,3:vec(Q(1,2)),4:pack([0,1,0,0,0,0,0,0],2),
   5:pack([1,0,0,0,1,0,0,0],4),6:pack([0,0,1,0,0,0,0,0],2),
   12:pack([0,1,0,1,0,0,0,0],4)}
C2={m:prod(q,q) for m,q in C.items()}
C2.update({2*m:scale(add(ONE,C[m]),1,2) for m in (4,5,12)})
assert len(C2)==9


@lru_cache(75000)
def pair_product(x):
    """Necessary alternatives (label, overlap of old supports) if two walls meet."""
    if any(sign(conj(x,s))<1 or sign(sub(x,conj(x,s)))<0 for s in range(DIM)):
        return ()
    z=square_root(x)
    if z is None:
        return tuple((m,False) for m,v in C2.items() if v==x)
    assert prod(z,z)==x
    return tuple((m,z!=v) for m,v in C.items() if all(y>=0 for y in sub(z,v)[1:]))


def compatibility(a,b):
    assert sign(a)==sign(b)==1
    return pair_product(prod(a,b))


def inverse(M):
    I=range(len(M))
    U=[[*row,*[ONE if i==j else ZERO for j in I]] for i,row in enumerate(M)]
    for i in I:
        p=U[i][i]
        assert p!=ZERO
        U[i]=[div(x,p) for x in U[i]]
        for j in I:
            if i!=j and (q:=U[j][i])!=ZERO:
                U[j]=[sub(a,prod(q,b)) for a,b in zip(U[j],U[i],strict=True)]
    return tuple(tuple(r[len(M):]) for r in U)


@lru_cache(None)
def dual(A):
    return inverse(tuple(tuple(ONE if i==j else scale(C[m],-1) for j,m in enumerate(row))
                         for i,row in enumerate(A)))


def diagonal(t):
    T,i=t
    assert T!=am.BIG
    return dual(mark.labels(T))[i][i]


def rational(a,b):
    return sign(sub(a,vec(b)))


@lru_cache(None)
def tree_inverse(token):
    """Recover the two marked entries of a spherical inverse from the rooted tree."""
    edges=[]
    marks=[]
    def grow(root):
        j=len(marks)
        marks.append(root[0])
        for m,c in root[1]:
            r=grow(c)
            edges.append((j,r,m))
        return j
    grow(token)
    t,=[i for i,v in enumerate(marks) if v]
    A=[[2 for x in marks] for y in marks]
    if any(m>=7 for i,j,m in edges):
        return None
    for i,j,m in edges:
        A[i][j]=A[j][i]=m
    for i in range(len(marks)):
        A[i][i]=1
    H=dual(tuple(map(tuple,A)))
    if t==0:
        return recip(H[0][0])
    a,b,c=H[0][0],H[0][t],H[t][t]
    return div(scale(b,-1),sub(prod(a,c),prod(b,b)))


@lru_cache(2048)
def projected(U):
    if any(v and v[0]==comp.TAIL for row in U for v in row):
        return None
    A=tuple(tuple(tree_inverse(v[1]) if v else ZERO for v in row) for row in U)
    for i,row in enumerate(A):
        for j,x in enumerate(row):
            assert x is not None and x==A[j][i]
            l,u=comp.interval(U[i][j])
            y=x if i==j else scale(x,-1)
            assert rational(y,l)>=0 and rational(y,u)<=0
    H=inverse(A)
    assert all(sign(x)<0 for row in H for x in row)
    return H


def group_heights(U):
    H=projected(U)
    if not H:
        return (None,)*len(U)
    return tuple(scale(recip(row[j]),-1) for j,row in enumerate(H))


@lru_cache(65536)
def overlap(X,Y):
    """Exact value and its rounding keys, with the multiplicity of each match."""
    if not X or not Y:
        return ((ZERO,0,0,()),)
    D,*w=X[0]
    x=tuple(w)
    result=set(overlap(X[1:],Y))
    for j,(E,*b) in enumerate(Y):
        if E!=D:
            continue
        for y in cm.placements(D,tuple(b)):
            p=prod(prod(C[x[1]],C[y[1]]),dual(mark.labels(D))[x[0]][y[0]])
            l,u,_=cm.piece(D,x,y)
            assert rational(p,Q(l,cm.UNIT))>=0 and rational(p,Q(u,cm.UNIT))<=0
            for r,a,c,s in overlap(X[1:],Y[:j]+Y[j+1:]):
                result.add((add(p,r),l+a,u+c,tuple(sorted(s+(D,)))))
    return tuple(sorted(result))


@lru_cache(60000)
def single_heights(n,k,t,u):
    """A known finite exchange or an unrestricted (possibly pooled) contact."""
    m=k[1][0][1]
    if m not in C or am.BIG in (t[0],u[0]):
        return None
    allowed=set(cm.alternatives(k[1],t,u,n))
    if not allowed:
        return ()
    l,h=cm.floor(cm.core.weight(m)),cm.ceil(cm.weight(m,True))
    a,b=diagonal(t),diagonal(u)
    R=overlap(strip.root_data(t)[3],strip.root_data(u)[3])
    found=set()
    values=set()
    for c,x,y,S in R:
        key=l+x,h+y,S
        if key in allowed:
            found.add(key)
            q=add(C[m],c)
            z=prod(q,q)
            g=sub(prod(a,z),recip(b))
            if sign(g)>0:
                values.add(g)
    assert found==allowed
    return tuple(sorted(values))


def dominant(a,s):
    b=conj(a,s)
    return sign(sub(scale(b,sign(b)),a))>0


def fingerprint(a):
    return tuple(sign(conj(a,s)) for s in range(DIM))


def statistics(rows):
    known={a for a in rows if a is not None}
    small=sorted(a for a in known if rational(a,1)<=0)
    d=Counter()
    for i,a in enumerate(small):
        for b in small[i:]:
            d["tested"]+=1
            if fingerprint(a)!=fingerprint(b):
                d["different_signs"]+=1
                continue
            v=prod(a,b)
            allowed=pair_product(v)
            if not allowed:
                d["other_exclusions"]+=1
            else:
                d["allowed"]+=1
                if all(o for m,o in allowed):
                    d["requires_overlap"]+=1
                if all(m==2 for m,o in allowed):
                    d["orthogonal_only"]+=1
    return dict(distinct_heights=len(known),distinct_small=len(small),
                dominant_small=sum(any(dominant(a,s) for s in range(1,DIM)) for a in small),
                small_signs=len(set(fingerprint(a) for a in small)),**d)


def domain(n):
    G=Counter()
    d=Counter()
    for g,U,P in comp.completions(n):
        heights=group_heights(U)
        for a,(_,gl,gu,*_) in zip(heights,dr.effects(U,P),strict=True):
            d["group_entries"]+=1
            if a is not None:
                assert rational(a,gl)>=0 and (gu is None or rational(a,gu)<=0)
                d["group_known"]+=1
            G[a]+=1
    for k,r,L,R,cnt in cm.graph(n):
        for (f,graph) in [(k,L)]+([(r,R)] if k!=r else []):
            for t,row in graph.items():
                values=set()
                for u,(l,h,*_) in row.items():
                    d["single_matches"]+=1
                    H=single_heights(n,f,t,u)
                    if H is None:
                        values.add(None)
                        continue
                    d["single_known"]+=1
                    assert h
                    for a in H:
                        w=add(ONE,prod(a,diagonal(u)))
                        if rational(w,l)>=0 and rational(w,h)<=0:
                            values.add(a)
                if len(values)==1 and None not in values:
                    d["single_unique_height"]+=1
                if None not in values and values and all(rational(a,1)<=0 for a in values):
                    d["single_known_small"]+=1
                G.update(values)
    return dict(dimension=n,**d,**statistics(G))


def measured(fixture):
    sample=fixture.example()
    F,_,dot,walls,G,V,rays,norms,actual=sample
    def to_vec(v):
        l=lcm(v.a.denominator,v.b.denominator)
        return pack([int(l*v.a),0,0,0,int(l*v.b),0,0,0],l)
    def height(v,i):
        return to_vec((dot(rays[v],walls[i])*dot(rays[v],walls[i]))/(2*norms[v]))
    counts=Counter()
    obs=defaultdict(dict)
    for g,U,S,R in comp.measured_sides(G,V):
        for h,a in enumerate(group_heights(U)):
            i=S[h]
            v,=[j for j,I in enumerate(V) if set(I)==(set(S)|set(R))-{i}]
            assert a==height(v,i)
            assert i not in obs[v]
            obs[v][i]=a
            counts["simplex_vertices"]+=1
    table={(v,w):(t,k) for (v,j,w,f),(k,t,*_) in
           zip(mat.ex.sample_templates(G,V),mat.ex.measurement(sample,fixture),strict=True)}
    for (v,w),(t,k) in table.items():
        if k[0]!=1 or k[1][0][1]==0:
            continue
        i,=set(V[w])-set(V[v])
        b=height(v,i)
        H=single_heights(8,k,t,table[w,v][0])
        if H is not None:
            assert b in H
        obs[v][i]=b
        counts["finite_singletons"]+=1
    for v,row in obs.items():
        for i,j in combinations(row,2):
            z=-G[i][j]/2
            if (z-1).sign()>0:
                assert sign(sub(prod(row[i],row[j]),ONE))>0
                counts["disjoint_pairs"]+=1
                continue
            m,=[m for m,c in C.items() if c==to_vec(z)]
            ok=compatibility(row[i],row[j])
            overlap=prod(row[i],row[j])!=C2[m]
            assert (m,overlap) in ok,(v,i,j,m,ok)
            counts["meeting_pairs"]+=1
            if overlap:
                counts["overlapping_pairs"]+=1
    return dict(counts)


def symbolic():
    tests=0
    for m,b in C2.items():
        v=square_root(b)
        assert v==C.get(m)
        if b!=ZERO:
            assert (m,False) in pair_product(b)
    for m in range(1,258):
        v=pack([((i+1)*m*m+11*i+3*i*i+5*m)%13-6 for i in range(8)],m)
        if v==ZERO:
            continue
        rec=recip(v)
        assert prod(v,rec)==ONE
        assert sign(v)==sign(rec) and sign(prod(v,v))==1
        assert square_root(prod(v,v))==scale(v,sign(v))
        tests+=1
    # Two positive heights outside the same square class with no cosine exception.
    assert not compatibility(vec(Q(1,7)),vec(Q(1,11)))
    a=sub(C2[5],vec(Q(1,4)))
    assert sign(conj(a,4))<0 and not compatibility(a,vec(Q(1,4)))
    b=sub(C2[5],vec(Q(1,2)))
    assert dominant(b,4) and not compatibility(b,b)
    return dict(exact_squares=tests,cosine_squares=len(C2),independent_obstructions=3)
