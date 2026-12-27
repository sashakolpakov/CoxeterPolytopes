"""The two contacts at the ends of a transversal with two observed positive legs."""
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from . import compact_angular_section as sec,compact_angular_returns as ret
from . import compact_angular_shared as sh,compact_angular_legs as leg
from . import compact_angular_conjugates as alg,compact_angular_extension as ex
from . import compact_angular_branches as branch,compact_angular_completion as comp
from . import compact_endpoint_reach as core,compact_angular_model as am
from .compact_angular_conjugates import ZERO,ONE,add,sub,prod,scale,div,sign,C
from .compact_angular_legs import compare,square
DESCRIPTION="research/global_formulation/compact_angular_alignment.md"


def radical(a,b,t):
    """Sign of a+b sqrt(t), using only ordered-field operations."""
    s=sign(a)
    z=sign(b)
    if not z:
        return s
    if not s or s==z:
        return z
    return s*compare(square(a),prod(square(b),t))


@lru_cache(40000)
def cosine(a,t):
    """Direct contact label for a+sqrt(t). Zero is a disjoint pair."""
    assert sign(t)>0
    gap=radical(sub(a,ONE),ONE,t)
    if gap==1:
        return 0
    if not gap or radical(a,ONE,t)<0:
        return -1
    # Cheap exact tests in the original field take care of the most common possibilities.
    for m,v in C.items():
        if square(sub(v,a))==t and compare(v,a)>0:
            return m
    if a==ZERO:
        return next((m for m,v in alg.C2.items() if v==t),-1)
    # The remaining finite possibilities require a nontrivial quadratic extension.
    if alg.square_root(t) is not None:
        return -1
    p,q=(ONE,ZERO),(a,ONE)
    for i in range(2,121):
        c=sub(scale(add(prod(a,q[0]),prod(q[1],t)),2),p[0])
        d=sub(scale(add(q[0],prod(a,q[1])),2),p[1])
        if radical(sub(c,q[0]),sub(d,q[1]),t)>=0:
            return -1
        if c==scale(ONE,-1) and d==ZERO:
            return i if 120%i==0 else -1
        p,q=q,(c,d)
    return -1


@lru_cache(None)
def plain(cell,j):
    """Cell on K-h with the additional optional bond from the removed node j."""
    T,b,mark,ties=cell
    if j<0:
        return ((cell,()),)
    A=sh.graph(T,b)
    assert not mark>>j&1
    out=[]
    for L in ex.cparts(A,(j,)):
        U,perms=branch.isos(core.sub(A,L))
        choices=[]
        for p in perms:
            mask=sum(1<<p[i] for i,v in enumerate(L) if mark>>v&1)
            links=tuple(sorted((p[L.index(i)],m) for i,m in ties if i in L))
            bond,=[(p[i],A[j][v]) for i,v in enumerate(L) if A[j][v]!=2]
            choices.append((links,mask,bond))
        links,mask,bond=min(choices)
        assert links or not mask
        out.append(((U,5,mask,links),bond))
    return tuple(out)


@lru_cache(None)
def view(s,k,j):
    assert k>=0 and j>=0
    rows=leg.label(s)
    cells=[x for i,c in enumerate(rows) for x in plain(c,j if i==k else -1)]
    B=leg.erase(rows,k,j)
    assert tuple(sorted(sh.code(T,b,(),ties) for (T,b,m,ties),_ in cells if ties))==B
    G,_=leg.profile(B)
    T,b,mask,ties=rows[k]
    a=alg.dual(sh.graph(T,b))[j][j]
    nu=C[dict(ties).get(j,2)]
    alpha=add(nu,sh.sumk(prod(C[z[1]],sh.weights(c)[z[0]]) for c,z in cells if z and c[3]))
    assert add(G,prod(a,square(alpha)))==s[1] and sign(alpha)>0
    d=sub(ONE,div(G,s[1]))
    k2=div(ONE,prod(a,sub(ONE,d)))
    visible=tuple(sorted((c,z) for c,z in cells if c[3]))
    hidden=tuple(sorted((c,z) for c,z in cells if not c[3]))
    return B,(alpha,a,k2,d,visible,hidden)


def alignable(c,e,perm):
    T,b,m,ties=c
    U,d,s,links=e
    return (T,b,ties)==(U,d,tuple(sorted((perm[i],w) for i,w in links)))


@lru_cache(150000)
def paircell(x,y):
    """Contact product and deletion data, using the same component symmetry."""
    if x==() or y==():
        if x:
            (T,b,m,ties),bx=x
            y=((T,b,0,()),())
        else:
            (T,b,m,ties),by=y
            x=((T,b,0,()),())
    c,u=x
    e,v=y
    T,b,m,ties=c
    if c[:2]!=e[:2]:
        return ()
    D=alg.dual(sh.graph(T,b))
    out=set()
    for p in sh.sym(T):
        if not alignable(c,e,p):
            continue
        marks=sum(1<<p[i] for i in range(T[1]) if e[2]>>i&1)
        q=prod(prod(C[u[1]],C[v[1]]),D[u[0]][p[v[0]]]) if u and v else ZERO
        L=[]
        for i in range(T[1]):
            a=prod(C[u[1]],D[i][u[0]]) if u else ZERO
            b0=prod(C[v[1]],D[i][p[v[0]]]) if v else ZERO
            if a!=ZERO or b0!=ZERO:
                L.append((D[i][i],a,b0,(m|marks)>>i&1))
        out.add((q,(m&marks).bit_count(),tuple(sorted(L))))
    return tuple(sorted(out))


@lru_cache(100000)
def match(X,Y,optional=False):
    """Visible components match exactly. Hidden branches allow any partial matching."""
    if not X:
        if not Y:
            return ((ZERO,0,0,()),)
        if not optional:
            return ()
        return tuple((q,d,r,tuple(sorted((a,y,x,m) for a,x,y,m in F)))
                     for q,d,r,F in match(Y,(),True))
    out=set()
    row=X[0]
    T=row[0][0]
    for j in range(-int(optional),len(Y)):
        v=Y[j] if j>=0 else ()
        choices=paircell(row,v)
        if not choices:
            continue
        rest=(Y[:j]+Y[j+1:]) if j>=0 else Y
        for r,d,k,Z in match(X[1:],rest,optional):
            for q,h,L in choices:
                out.add((add(q,r),d+h,k+T[1],tuple(sorted(L+Z))))
    return tuple(sorted(out))


def triangles(t,z,a,b,columns):
    """Additional triangle incidences on the crossing edge, or a forbidden equality."""
    count=1
    A,B=alg.recip(a),alg.recip(b)
    base=sub(prod(A,B),add(square(z),t))
    k=scale(z,-2)
    for d,x,y,marked in columns:
        xy=scale(prod(x,y),2)
        e=add(add(prod(A,square(y)),prod(B,square(x))),prod(xy,z))
        v=radical(add(prod(d,base),e),add(prod(d,k),xy),t)
        if v==0 or (v>0 and marked):
            return 0
        if v>0:
            count+=1
    return count if count<=4 else 0


@lru_cache(100000)
def labels(n,B,L,R):
    G,_=leg.profile(B)
    a,x,t,d,X,U=L
    b,y,v,e,Y,W=R
    sq=prod(t,v)
    z=div(prod(a,b),G)
    ans=set()
    for p,l,k,F in match(X,Y):
        for q,_,h,J in match(U,W,True):
            if k+h>=n:
                continue
            m=cosine(sub(z,add(p,q)),sq)
            if m<0:
                continue
            c=triangles(sq,z,x,y,F+J)
            if c and (m or c==1):
                ans.add((m,c,l))
    return tuple(sorted(ans))

@lru_cache(None)
def views(n):
    data=defaultdict(lambda:defaultdict(list))
    for s in sh.catalog(n):
        for k,j,count in sec.positions(n,s):
            if k<0:
                continue
            B,L=view(s,k,j)
            data[B][L].append((s,k,j))
    return {B:{L:tuple(x) for L,x in D.items()} for B,D in data.items()}


def domain(n):
    count=Counter()
    tables=views(n)
    for B,V in tables.items():
        count["views"]+=len(V)
        count["directions"]+=sum(map(len,V.values()))
        current=set()
        for L,R in combinations_with_replacement(V,2):
            count["pairs"]+=1
            T=labels(n,B,L,R)
            assert T==labels(n,B,R,L)
            if not T:
                continue
            current.update((L,R))
            count["surviving_pairs"]+=1
            count["singleton_only"]+=all(c==1 for m,c,l in T)
            count["disjoint_only"]+=all(not m for m,c,l in T)
            count["quadrilateral_required"]+=all(l for m,c,l in T)
        count["positive_partner"]+=len(current)
    return dict(dimension=n,bases=len(tables),counts=dict(count))


def symbol():
    count=0
    for m,v in alg.C2.items():
        assert cosine(ZERO,v)==m if m!=2 else v==ZERO
        count+=1
    # cos(pi/15)=cos(2pi/5)cos(pi/3)+sin(2pi/5)sin(pi/3)
    a=scale(sub(C[5],C[3]),1,2)
    t=prod(sub(ONE,square(scale(a,2))),alg.vec(Q(3,4)))
    assert cosine(a,t)==15
    assert cosine(alg.vec(Q(-1,4)),alg.vec(Q(1,16)))==2
    assert cosine(alg.vec(Q(1,5)),alg.vec(Q(16,25)))==-1
    assert cosine(ONE,ONE)==0
    assert cosine(alg.vec(Q(1,4)),alg.vec(Q(1,16)))==3
    return dict(symbols=count+5)


def measured(fixture):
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
        P=tables[g,U]
        for h,star in sh.projected_group(8,g,U,P):
            v,=[v for v,I in enumerate(V) if set(I)==(set(S)|set(R))-{S[h]}]
            s=sh.signature(g,U,h,star)
            lookup[v,S[h]]=s
    def axis(p,h,j):
        s=lookup[p,h]
        T,E=next((T,E) for T,E in am.match_components(V[p],G,ts) if j in E)
        ties=tuple((r,label(h,i)) for r,i in enumerate(E) if G[h][i]!=0)
        if not ties:
            return None
        marks=[r for r,i in enumerate(E) if edge[p,i][1]==h]
        cell=sh.code(T,5,marks,ties)
        k=leg.label(s).index(cell)
        f=next(r for r in sh.sym(T) if sum(1<<r[i] for i in marks)==cell[2]
               and tuple(sorted((r[i],m) for i,m in ties))==cell[3])
        return view(s,k,f[E.index(j)])
    edge={}
    for p,I in enumerate(V):
        for i in I:
            q,=[q for q,J in enumerate(V) if q!=p and set(I)-{i}<=set(J)]
            w,=set(V[q])-set(I)
            edge[p,i]=(q,w)
    counts=Counter()
    for (p,h),s in lookup.items():
        for j in V[p]:
            q,w=edge[p,j]
            if w==h or (q,h) not in lookup:
                continue
            left=axis(p,h,j)
            right=axis(q,h,w)
            if left is None or right is None:
                assert left!=right
                counts["one_zero"]+=1
                continue
            B,L=left
            D,R=right
            assert B==D
            A=labels(8,B,L,R)
            marks=lambda p,h:set(i for i in V[p] if edge[p,i][1]==h)
            m=label(j,w)
            c=len(marks(p,w))
            v=len(marks(p,h)&marks(q,h))
            assert (m,c,v) in A,(p,h,j,q,w,m,c,v,A)
            assert labels(8,B,R,L)==A
            counts["positive_legs"]+=1
            counts["disjoint"]+=int(not m)
            counts["on_triangle"]+=int(c>=2)
            counts["meeting_quads"]+=v
    assert counts["positive_legs"]+counts["one_zero"]==344
    return dict(counts)
