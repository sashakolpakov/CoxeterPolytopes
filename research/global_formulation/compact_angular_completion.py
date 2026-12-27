"""A complete family of projected simplex Gram entries from connected marks."""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,permutations
from . import compact_angular_extension as ex,compact_angular_intersection as ix
from . import compact_angular_model as am,compact_endpoint_reach as core
from . import compact_angular_incidence as mark,compact_angular_groups as gr
from .compact_distances import O,Z
DESCRIPTION="research/global_formulation/compact_angular_completion.md"
UNIT=1<<34
TAIL=UNIT+1


def interval(a):
    if isinstance(a,tuple):
        a=a[0]
    if a==TAIL:
        return Q(9,10),O
    assert 0<=a<=UNIT
    if a in (0,UNIT):
        return (Q(a,UNIT),)*2
    return Q(2*a-1,2*UNIT),Q(2*a+1,2*UNIT)


def projected(A,J,upper=False):
    """Diagonals and negatives of off-diagonals. Use one endpoint for all bond weights."""
    K=tuple(j for j in range(len(A)) if j not in J)
    C=core.inverse(core.sub(A,K),upper)
    links={i:tuple((a,core.weight(A[i][j],upper)) for a,j in enumerate(K) if A[i][j]!=2) for i in J}
    def entry(i,j):
        c=sum((x*C[a][b]*y for a,x in links[i] for b,y in links[j]),Z)
        return 1-c if i==j else core.weight(A[i][j],upper)+c
    return tuple(tuple(entry(i,j) for j in J) for i in J)


def rounded(x,y):
    a=round(x*UNIT)
    assert round(y*UNIT)==a and 0<=x<=1 and 0<=y<=1,(x,y,a)
    if x==0:
        assert y==a==0
    if a in (0,UNIT):
        assert x==y==Q(a,UNIT),(x,y)
    l,h=interval(a)
    assert l<=x<=h and l<=y<=h
    return a


def metric_token(A,J):
    if len(A)==2 and A[0][1]==7:
        assert len(J)==2
        return ((UNIT,TAIL),(TAIL,UNIT))
    L=projected(A,J)
    H=projected(A,J,True)
    return tuple(tuple(rounded(x,y) for x,y in zip(u,v,strict=True)) for u,v in zip(L,H,strict=True))


def rooted(A,i,j,omit):
    """The component of i with j distinguished, after erasing the other marks."""
    def grow(v,prev):
        return (int(v==j),tuple(sorted((m,grow(w,v)) for w,m in enumerate(A[v])
              if w!=v and w!=prev and w not in omit and m!=2)))
    return grow(i,-1)


@lru_cache(None)
def order_of(label):
    return 1+sum(order_of(t) for m,t in label[1])


def token(A,J):
    M=metric_token(A,J)
    rows=[]
    marks=frozenset(J)
    for a,i in enumerate(J):
        row=[]
        for b,j in enumerate(J):
            value=M[a][b]
            if value:
                label=rooted(A,i,j,marks-{i,j})
                row.append((value,label))
            else:
                row.append(0)
        rows.append(tuple(row))
    return tuple(rows)


def retained_rank(U,n):
    I=tuple(range(len(U)))
    size={i:order_of(U[i][i][1])-1 for i in I}
    if any(d>n-len(I)+1 for d in size.values()):
        return False
    common={}
    for i,j in combinations(I,2):
        if U[i][j]:
            together=order_of(U[i][j][1])-2
            r=size[i]+size[j]-together
            if not 0<=r<=min(size[i],size[j]):
                return False
            common[i,j]=r
    for k in range(2,len(I)+1):
        for J in combinations(I,k):
            loss=sum(size[i] for i in J)-sum(common.get(e,0) for e in combinations(J,2))
            if loss>n-len(I)+1:
                return False
    return True


def marked_types(n):
    for T in ex.components(n):
        for b in ex.versions(T):
            A=mark.labels(T,b)
            for size in range(1,min(len(A),4)+1):
                if b>=6 and size<2:
                    # A retained node with this bond could not meet another side.
                    continue
                for M in combinations(range(len(A)),size):
                    U=token(A,M)
                    for order in permutations(range(size)):
                        L=tuple(M[i] for i in order)
                        yield T,L,core.sub(A,L),core.sub(U,order)


@lru_cache(None)
def lookup(n):
    by_shape=defaultdict(lambda:defaultdict(list))
    pair=defaultdict(set)
    for T,L,D,U in marked_types(n):
        by_shape[D][U].append((T,L))
        if len(D)==2:
            pair[D[0][1],U[0][0],U[1][1]].add((U[0][1],U[1][0]))
    return ({D:dict(r) for D,r in by_shape.items()},{k:tuple(sorted(b)) for k,b in pair.items()})


def components(U,deleted):
    left=set(range(len(U)))-{deleted}
    while left:
        seen={min(left)}
        while True:
            test=seen|{i for j in seen for i in left if U[i][j]}
            if test==seen:
                break
            seen=test
        left-=seen
        yield tuple(sorted(seen))


def parts(U):
    return tuple(tuple(components(U,h)) for h in range(len(U)))


def check_rank(n,D,U,P):
    tables,_=lookup(n)
    cap=n-len(D)+1
    for seq in P:
        needed=0
        for J in seq:
            pool=tables.get(core.sub(D,J),{}).get(core.sub(U,J))
            if not pool:
                return False
            needed+=min(T[1]-len(J) for T,L in pool)
            if needed>cap:
                return False
    return True


def possibilities(n,D):
    tables,options=lookup(n)
    S=tuple(range(len(D)))
    a=len(D)-1
    for h,k in combinations(S,2):
        X=tuple(t for t in S if t not in (h,k))
        left=tables.get(core.sub(D,(h,)+X),{})
        right=tables.get(core.sub(D,(k,)+X),{})
        common=tuple(range(1,a))
        neighbors=defaultdict(list)
        for V in right:
            neighbors[core.sub(V,common)].append(V)
        for W in left:
            for V in neighbors.get(core.sub(W,common),()):
                choices=options.get((D[h][k],W[0][0],V[0][0]),())
                if D[h][k]==2:
                    choices=((0,0),)+choices
                if not choices:
                    continue
                U=[[0]*len(S) for _ in S]
                for t,B in ((h,W),(k,V)):
                    for i,r in enumerate((t,)+X):
                        for j,s in enumerate((t,)+X):
                            U[r][s]=B[i][j]
                for c,d in choices:
                    U[h][k],U[k][h]=c,d
                    A=tuple(map(tuple,U))
                    P=parts(A)
                    if tuple(t for t in S if len(P[t])==1)[:2]!=(h,k):
                        continue
                    if retained_rank(A,n) and check_rank(n,D,A,P):
                        yield A,P


def monotone(A,L):
    return all((interval(A[i][j])[0]<=y if i==j else interval(A[i][j])[1]>=y)
               for i,row in enumerate(L) for j,y in enumerate(row))


def total_test(n,g):
    a,A=gr.catalog()[g]
    S=tuple(range(a+1))
    return [[projected(A,S)]]+[[projected(M,S) for M in V] for V in ix.families(n)[g].values()]


def mark_filter(n,D,A,S,U,P):
    tables=lookup(n)[0]
    permit=ix.permitted(n)
    rep=ex.representatives(n)
    out=[]
    for h in S:
        choice=[]
        for J in P[h]:
            pool=tables[core.sub(D,J)][core.sub(U,J)]
            allow=[permit[ex.rooted_key(len(S)-1,A,h,j)] for j in J]
            take=tuple((T,L) for T,L in pool if all((T,rep[T][i]) in b for i,b in zip(L,allow,strict=True)))
            if not take:
                return None
            choice.append((J,take))
        if sum(min(T[1]-len(J) for T,L in V) for J,V in choice)>n-len(S)+1:
            return None
        out.append(tuple(choice))
    return tuple(out)


def completions(n):
    grouped=defaultdict(list)
    permit=ix.permitted(n)
    for g,(a,A) in enumerate(gr.catalog()):
        if a==1:
            continue
        S=tuple(range(a+1))
        if any(not permit[ex.rooted_key(a,A,h,i)] for h in S for i in S if h!=i):
            continue
        grouped[core.sub(A,S)].append((g,A,total_test(n,g)))
    for D,pools in grouped.items():
        S=tuple(range(len(D)))
        for U,P in possibilities(n,D):
            for g,A,tests in pools:
                if not all(any(monotone(U,L) for L in seq) for seq in tests):
                    continue
                parts=mark_filter(n,D,A,S,U,P)
                if parts:
                    yield g,U,parts


def measured_sides(G,V):
    """Use the same connected marks and side ordering as the original groups."""
    def label(i,j):
        if i==j:
            return 1
        x=-G[i][j]
        if (x-2).sign()>0:
            return 0
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        assert x*x==1+x
        return 5
    titles={t:j for j,t in enumerate(gr.catalog())}
    def core_key(S,R):
        a=len(S)-1
        for k in range(5-a):
            for K in combinations(R,k):
                nodes=(*S,*K)
                A=tuple(tuple(label(i,j) for i in nodes) for j in nodes)
                B,perm=gr.choose_key(A,tuple(range(a+1)))
                if (a,B) in titles:
                    return titles[a,B],tuple(nodes[j] for j in perm[:a+1])
        raise ValueError((S,R))
    faces=defaultdict(set)
    for v,I in enumerate(V):
        J=set(I)
        blocks=defaultdict(list)
        for i in I:
            B,=[set(B) for B in V if B!=I and J-{i}<=set(B)]
            h,=B-J
            blocks[h].append(i)
        for h,L in blocks.items():
            assert 1<=len(L)<=4
            S=tuple(sorted([*L,h]))
            R=tuple(sorted(J-set(L)))
            faces[S,R].add(v)

    for (T,R),vertices in faces.items():
        g,S=core_key(T,R)
        a,A=gr.catalog()[g]
        assert len(vertices)==a+1
        if a<2:
            continue
        Aall=tuple(tuple(label(i,j) for i in (*S,*R)) for j in (*S,*R))
        target=token(Aall,tuple(range(len(S))))
        yield g,target,S,R


def rank_report(n,measured):
    count=Counter()
    totals=Counter()
    active=set()
    matrices=set()
    for g,U,P in completions(n):
        count[g]+=1
        totals[len(U)-1]+=1
        if (g,U) in measured:
            active.add((g,U))
        matrices.add(U)
    assert active==measured,measured-active
    return dict(dimension=n,counts_by_group=dict(count),by_size=dict(totals),distinct_matrices=len(matrices),
         active_observations=len(active),groups=len(count),largest_group=max(count.values()),total=sum(count.values()))
