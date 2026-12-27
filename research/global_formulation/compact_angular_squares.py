"""Couple two group records by their common contacts.

A mixed product for each spherical component supplies the two by two
Schur complement. Every occurrence with contacts records those contacts,
including components with no marks. Unused components do not enter.
"""
from collections import Counter,defaultdict
from itertools import product,combinations
from functools import lru_cache
from . import compact_angular_continuation as carry,compact_angular_shared as sh
from . import compact_angular_slots as slot,compact_angular_legs as leg
from . import compact_angular_conjugates as alg,compact_angular_affine as ab
from . import compact_angular_completion as comp,compact_angular_network as net
from . import compact_angular_branches as branch,compact_angular_extension as ex
from . import compact_angular_model as am,compact_endpoint_reach as core
from .compact_angular_conjugates import ONE,ZERO,C,C2,add,sub,prod,sign
from .compact_angular_legs import compare,square
DESCRIPTION="research/global_formulation/compact_angular_squares.md"


def move(U,f):
    return tuple(sorted((f[i],m) for i,m in U))


@lru_cache(60000)
def block(T,b,U,V):
    return min((T,b,move(U,f),move(V,f)) for f in sh.sym(T))


@lru_cache(80000)
def glue(x,y):
    T,b,s,U=x
    if x[:2]!=y[:2]:
        return ()
    _,_,t,V=y
    return tuple(sorted({block(T,b,U,move(V,f)) for f in sh.sym(T)
                        if not any(t>>i&1 and s>>r&1 for i,r in enumerate(f))}))


def choices(X,Y):
    """Partial identifications of touched occurrences, modulo local symmetries."""
    if not X:
        yield tuple(block(T,b,(),V) for T,b,m,V in Y)
        return
    x=X[0]
    T,b,s,U=x
    for Q in choices(X[1:],Y):
        yield (block(T,b,U,()),)+Q
    for k,y in enumerate(Y):
        if k and y==Y[k-1]:
            continue
        for z in glue(x,y):
            for Q in choices(X[1:],Y[:k]+Y[k+1:]):
                yield (z,)+Q


@lru_cache(200000)
def cost(A,U,V):
    c=ab.cost(A,U)
    d=ab.cost(A,V)
    r=ZERO
    if U and V:
        D=alg.dual(A)
        r=sh.sumk(prod(prod(C[m],C[b]),D[i][j]) for i,m in U for j,b in V)
    return c,d,r


@lru_cache(150000)
def piece(R,L):
    T,b,U,V=R
    where={j:i for i,j in enumerate(L)}
    return cost(core.sub(sh.graph(T,b),L),tuple((where[j],m) for j,m in U if j in where),
                tuple((where[j],m) for j,m in V if j in where))


@lru_cache(80000)
def entries(R):
    T,b,U,V=R
    return piece(R,tuple(range(T[1])))


@lru_cache(80000)
def amounts(R):
    T,b,U,V=R
    if not U or not V:
        j=int(bool(V))
        return tuple((ZERO,c,ZERO) if j else (c,ZERO,ZERO)
                     for c in ab.spectrum(T,b,U or V) if c!=ONE)
    n=T[1]
    seen=set()
    for m in range(1<<n):
        r=piece(R,tuple(net.active_bits(m)))
        if compare(r[0],ONE)<0 and compare(r[1],ONE)<0:
            seen.add(r)
    return tuple(sorted(seen))


def add3(a,b):
    return tuple(add(x,y) for x,y in zip(a,b,strict=True))


@lru_cache(200000)
def determinant(q,m):
    x,y,r=q
    # For a cosine outside the field, the two walls touch disjoint blocks.
    assert r==ZERO or m in C
    cost=C2[m] if r==ZERO else square(add(C[m],r))
    return sub(prod(sub(ONE,x),sub(ONE,y)),cost)


@lru_cache(60000)
def singular(rows,m):
    if not m:
        return False
    S={(ZERO,ZERO,ZERO)}
    for R in rows:
        new=set()
        for a in S:
            for b in amounts(R):
                q=add3(a,b)
                if compare(q[0],ONE)>=0 or compare(q[1],ONE)>=0:
                    continue
                d=sign(determinant(q,m))
                if not d:
                    return True
                if d>0:
                    new.add(q)
        S=new
    return False


def support(n,s,t,labels):
    x,y=slot.slots(s),slot.slots(t)
    p=prod(s[1],t[1])
    mask=sum(1<<m for m,h in labels)
    done=set()
    for a in choices(x,y):
        if sum(T[1] for T,b,U,V in a)>n:
            continue
        D=tuple(sorted(a))
        if D in done:
            continue
        done.add(D)
        r=sh.sumk(entries(R)[2] for R in D)
        if mask&1 and compare(p,square(add(ONE,r)))>0:
            yield D,0
        for z,b in sh.labels(p):
            if z==r:
                for m in net.active_bits(b&mask):
                    yield D,m

@lru_cache(80000)
def drops(R,i,j):
    L=tuple(k for k in range(R[0][1]) if k!=i and k!=j)
    return piece(R,L)


def sum_excluding(rows,i,j):
    r=(ZERO,ZERO,ZERO)
    for k,R in enumerate(rows):
        x=i[1] if i[0]==k else -1
        y=j[1] if j[0]==k else -1
        r=add3(r,drops(R,min(x,y),max(x,y)))
    return r


def markings(rows,a,g):
    for k,(T,b,U,V) in enumerate(rows):
        J=(U,V)[a]
        if J:
            w=leg.differences((T,b,0,J))[1]
            for j,t in enumerate(w):
                if compare(t,g)>0:
                    yield k,j


def corners(rows,labels,s,t):
    if not labels:
        return ()
    S=list(markings(rows,0,s[1]))
    T=list(markings(rows,1,t[1]))
    assert len(S)==s[0] and len(T)==t[0] and not set(S)&set(T)
    out=[]
    for i,j in product(S,T):
        v=sum_excluding(rows,i,j)
        assert compare(v[0],ONE)<0 and compare(v[1],ONE)<0
        y=sign(determinant(v,labels))
        assert y
        if y>0:
            out.append((i,j))
    return tuple(out)


@lru_cache(60000)
def transpose(rows):
    return tuple(sorted(block(T,b,V,U) for T,b,U,V in rows))


def reduced(rows,idx):
    """Delete one of the marked directions in the second group.

    Retain the old normals touching either wall and insert that incoming
    wall in place of its mark. The two new exterior walls are the first
    incoming wall and the deleted mark.
    """
    k,j=idx
    B=[]
    for l,(T,b,U,V) in enumerate(rows):
        A=sh.graph(T,b)
        for J in ex.cparts(A,(j,) if k==l else ()):
            f={v:i for i,v in enumerate(J)}
            one=tuple(sorted((f[v],m) for v,m in U if v in f))
            two=tuple((i,A[j][v]) for i,v in enumerate(J) if k==l and A[j][v]!=2)
            ties=tuple((f[v],m) for v,m in V if v in f)
            if not (one or two or ties):
                continue
            B.append((core.sub(A,J),one,two,ties))
    return B

@lru_cache(65000)
def slotify(A,U,V):
    if len(A)==2 and A[0][1]>=5:
        T,b=am.BIG,A[0][1]
        assert b<=6
        return block(T,b,U,V)
    T,perms=branch.isos(A)
    return block(T,5,move(U,perms[0]),move(V,perms[0]))


def transition(rows,m,j):
    # The marked node is replaced with the second entering wall.
    b,l=j
    label=dict(rows[b][2]).get(l,2)
    target=dict(rows[b][3]).get(l,2)
    B=reduced(rows,j)
    D=[slotify(A,x,y) for A,x,y,ties in B if not ties]
    a=sum(len(A) for A,x,y,ties in B if ties)
    J=[[1 if i==j else 2 for i in range(a+1)] for j in range(a+1)]
    i=0
    X=[] if m==2 else [(a,m)]
    Y=[] if target==2 else [(a,target)]
    for A,x,y,ties in B:
        if not ties:
            continue
        for k,r in enumerate(A):
            for h,u in enumerate(r):
                J[i+k][i+h]=u
        for k,u in ties:
            J[i+k][a]=J[a][i+k]=u
        X.extend((i+k,u) for k,u in x)
        Y.extend((i+k,u) for k,u in y)
        i+=len(A)
    if X or Y:
        D.append(slotify(tuple(map(tuple,J)),tuple(sorted(X)),tuple(sorted(Y))))
    return tuple(sorted(D)),label


def identify(rows,a):
    g=sub(sh.sumk(entries(Q)[a] for Q in rows),ONE)
    assert sign(g)>0
    marks=list(markings(rows,a,g))
    parts=[]
    for k,(T,b,U,V) in enumerate(rows):
        J=(U,V)[a]
        if J:
            parts.append((sh.code(T,b,tuple(j for p,j in marks if p==k),J),))
    return len(marks),g,tuple(sorted(parts))


def absolute(s,t,rows,m):
    if s>t:
        return t,s,transpose(rows),m
    if s==t:
        return s,t,min(rows,transpose(rows)),m
    return s,t,rows,m

def directed(n,s,t,rows,m):
    """Return every crossed receiving pair whose two group records are visible."""
    assert identify(rows,0)==s and identify(rows,1)==t
    moves=[]
    if m and m<=6:
        for j in markings(rows,1,t[1]):
            W,r=transition(rows,m,j)
            nxt=identify(W,0)
            if nxt[0]<2:
                continue
            rev=identify(W,1)
            assert rev[0]==t[0]
            moves.append(absolute(nxt,rev,W,r))
    return tuple(moves)


def neighbors(n,s,t,rows,m):
    here=(s,t,rows,m)
    back=(t,s,transpose(rows),m)
    return directed(n,*here)+directed(n,*back)


def admitted(n,record):
    s,t,rows,m=record
    if s not in sh.catalog(n) or t not in sh.catalog(n):
        return False
    if not slot.eligible(s) or not slot.eligible(t):
        return False
    return True


@lru_cache(None)
def profiles(n,key):
    items,table,rpt=carry.closed(n,key)
    family=set(items)
    stats=Counter()
    local={}
    for (s,t),options in table.items():
        nums=dict(options)
        stats["initial_pairs"]+=1
        for rows,m in support(n,s,t,options):
            if s==t and transpose(rows)<rows:
                continue
            stats["alignments"]+=1
            if singular(rows,m):
                stats["parabolic"]+=1
                continue
            q=corners(rows,m,s,t)
            if len(q) not in nums[m]:
                stats["contradict_count"]+=1
                continue
            rec=s,t,rows,m
            moves=neighbors(n,*rec)
            if any(not admitted(n,k) for k in moves):
                stats["invalid_return"]+=1
                continue
            stats["before_propagation"]+=1
            local[rec]=(len(q),tuple(k for k in moves if k[0] in family and k[1] in family))
    rounds=[]
    while True:
        reduced={k:v for k,v in local.items() if all(t in local for t in v[1])}
        rounds.append(len(reduced))
        if len(reduced)==len(local):
            break
        local=reduced
    stats["distinct_pairs"]=len({k[:2] for k in local})
    stats["positive_corners"]=sum(q>0 for q,W in local.values())
    stats["mandatory_returns"]=sum(len(W) for q,W in local.values())
    stats["all_crossings_quad"]=sum(q==s[0]*t[0] for (s,t,D,m),(q,W) in local.items())
    assert all(k in local[y][1] for k,(q,W) in local.items() for y in W)
    sizes=[]
    todo=set(local)
    while todo:
        S=[todo.pop()]
        for k in S:
            for y in local[k][1]:
                if y in todo:
                    S.append(y)
                    todo.remove(y)
        sizes.append(len(S))
    count=dict(stats)
    count.update(propagation=rounds,classes=dict(Counter(sizes)))
    return items,local,count


def domain(n):
    return dict(dimension=n,measurements={k:profiles(n,k)[2] for k in carry.pools(n)})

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

    def joint(p,h,w):
        rows=[]
        for J in ex.cparts(tuple(tuple(label(i,j) if i!=j else 1 for j in V[p]) for i in V[p])):
            S=[V[p][i] for i in J]
            U,W=[tuple((i,label(r,k)) for i,r in enumerate(S) if label(r,k)!=2) for k in (h,w)]
            if U or W:
                A=tuple(tuple(label(i,j) if i!=j else 1 for j in S) for i in S)
                rows.append(slotify(A,U,W))
        return tuple(sorted(rows))
    stats=Counter()
    controls=[]
    for p,data in lookup.items():
        for h,w in combinations(data,2):
            mark=label(h,w)
            s,t=data[h],data[w]
            rows=joint(p,h,w)
            assert (rows,mark) in set(support(8,s,t,[(mark,())]))
            assert not singular(rows,mark)
            C=corners(rows,mark,s,t)
            for i,(x,y,Q) in enumerate(((h,w,rows),(w,h,transpose(rows)))):
                count=0
                moves=Counter()
                for j in marks(p,y):
                    q,r,u=ends[p,j]
                    pair=marks(p,x)&marks(q,x)
                    count+=len(pair)
                    if x in lookup[q]:
                        moves[absolute(lookup[q][x],lookup[q][j],joint(q,x,j),label(x,j))]+=1
                assert count==len(C)
                assert Counter(directed(8,data[x],data[y],Q,mark))==moves
                stats["directed_crossings"]+=len(marks(p,y))
                stats["transported"]+=sum(moves.values())
            z=absolute(s,t,rows,mark)
            for key,items in carry.pools(8).items():
                if s in items and t in items:
                    L=profiles(8,key)[1]
                    assert z in L and L[z][0]==len(C)
                    stats["fixed_"+key]+=1
            stats["pairs"]+=1
            stats["quadrilaterals"]+=len(C)
            controls.append((p,h,w,z))
    assert stats["transported"] and stats["pairs"]==41
    return dict(stats),controls


def symbolic():
    # Two incoming walls perpendicular to each other after clearing
    # the old nodes, and the rank-three Euclidean corner with bonds 4,4.
    z=ZERO
    u=C2[4]
    assert determinant((u,u,u),2)==z
    assert sign(determinant((u,u,z),2))==1 and sign(determinant((u,u,u),3))==-1
    t=block(("A",1),5,((0,4),),((0,4),))
    assert singular((t,),2) and not singular((t,),3)
    assert not singular((t,),0)
    return {"synthetic_checks":6}
