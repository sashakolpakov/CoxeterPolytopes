"""Compare the two lists of retaining components without specifying a vertex forest."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import permutations
from fractions import Fraction as Q
from math import isqrt
from . import compact_angular_strips as strip,compact_angular_matching as mat
from . import compact_angular_branches as branch,compact_angular_extension as ex
from . import compact_angular_incidence as mark,compact_endpoint_reach as core
from .compact_distances import O,Z,root,Row
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_common.md"

# A nonzero determinant of the double Gram on at most ten walls,
# divided by 2^10 and by a principal determinant at most one.
UNIT=1<<296
GAP=(UNIT*UNIT)>>236
assert GAP>0


def floor(x):
    return x*UNIT//1


def ceil(x):
    return -floor(-x)


@lru_cache(None)
def weight(label,high):
    if label in (2,3,7):
        return {2:Z,3:O/2,7:O}[label]
    assert label in (4,5,6)
    d=5 if label==5 else label//2
    z=isqrt(d*UNIT**2)
    s=Q(z+int(high),UNIT)
    return (1+s)/4 if label==5 else s/2


@lru_cache(None)
def inverse(D,high):
    A=mark.labels(D)
    I=range(D[1])
    G=[[O if i==j else -weight(A[i][j],high) for j in I]+[Q(i==j) for j in I] for i in I]
    for i in I:
        p=G[i][i]
        assert p>0
        G[i]=[v/p for v in G[i]]
        for j in I:
            if i!=j and G[j][i]:
                q=G[j][i]
                G[j]=[a-q*b for a,b in zip(G[j],G[i],strict=True)]
    return tuple(tuple(r[D[1]:]) for r in G)


def enlarged(x):
    _,m,big=x
    return 7 if big else m


@lru_cache(None)
def diagonal(t):
    return max(0,UNIT-sum(ceil(weight(enlarged(x),True)**2*inverse(D,True)[x[0]][x[0]])
                          for D,*x in strip.root_data(t)[3]))


@lru_cache(None)
def piece(D,x,y):
    C,H=inverse(D,False),inverse(D,True)
    if x and y:
        a=weight(x[1],False)*weight(y[1],False)*C[x[0]][y[0]]
        b=weight(enlarged(x),True)*weight(enlarged(y),True)*H[x[0]][y[0]]
    else:
        a=b=Z
    def v(r,t):
        return weight(enlarged(t),False)*C[t[0]][r] if t else Z
    deletion=set()
    for r in range(D[1]):
        x0,y0=v(r,x),v(r,y)
        deletion.add(tuple(floor(p/H[r][r]) for p in (x0*x0,y0*y0,x0*y0)))
    return floor(a),ceil(b),tuple(sorted(deletion))


@lru_cache(300000)
def threshold(A,B,D,x,y):
    """Lower bound for the required enlarged q on the integer grid."""
    def need(a,b,c):
        return c+1+isqrt(max(0,A+a)*max(0,B+b)+GAP-1)
    return max(need(a,b,c) for a,b,c in piece(D,x,y)[2])


def compatible(contact,v,k):
    if not contact or contact[0]!=v:
        return k==2
    _,m,big=contact
    return k>=5 if big else k==m


@lru_cache(60000)
def masks(K,D,x,y):
    """All subsets of the at most three retained marks that could lie on this branch."""
    L=mark.labels(D)
    A=range(2,len(K))
    values=1
    for mask in range(1,1<<len(A)):
        # A block in the core cannot be split over two retaining components.
        if any(K[i][j]!=2 and (mask>>(i-2))%2!=(mask>>(j-2))%2 for i in A for j in A):
            continue
        I=[i for i in A if mask&(1<<(i-2))]
        choices={i:tuple(r for r in range(D[1]) if compatible(x,r,K[1][i]) and
                         compatible(y,r,K[0][i])) for i in I}
        def fits(k,seq):
            if k==len(I):
                return True
            i=I[k]
            return any(fits(k+1,seq+(r,)) for r in choices[i] if r not in seq and
                       all(K[i][I[j]]==L[r][s] for j,s in enumerate(seq)))
        if fits(0,()):
            values|=1<<mask
    return values


@lru_cache(None)
def merge(x,y):
    return sum(1<<a for a in {i|j for i in range(8) if x&(1<<i)
                              for j in range(8) if y&(1<<j) and not i&j})


@lru_cache(None)
def placements(D,y):
    w,k,big=y
    return tuple(sorted({(p[w],k,big) for p in branch.isos(mark.labels(D))[1]}))





def alternatives(K,t,u,n,check=True):
    """Partial matching recurrence using rank, possible marks and scalar costs."""
    assert n<=10 and 3<=len(K)<=5 and K[0][1]!=0
    full=1<<((1<<(len(K)-2))-1)
    X=strip.root_data(t)[3]
    Y=strip.root_data(u)[3]
    A,B=diagonal(t),diagonal(u)
    # Each matched branch with type D avoids the need for an additional D.
    # Track the total savings by type, with no unaffected components.
    @lru_cache(None)
    def visit(left,right):
        if not left and not right:
            return {(0,1,0,0,0,())}
        terms=set()
        def attach(D,x,y,other):
            a,b,_=piece(D,x,y)
            allow=masks(K,D,x,y)
            price=threshold(A,B,D,x,y) if check else 0
            for size,I,l,r,z,saved in other:
                if D[1]+size>n-1:
                    continue
                key=tuple(sorted(saved+(D,))) if x and y else saved
                terms.add((D[1]+size,merge(I,allow),a+l,b+r,max(price,z),key))
        if left:
            D,*xx=left[0]
            x=tuple(xx)
            attach(D,x,(),visit(left[1:],right))
            for i,(E,*yy) in enumerate(right):
                if D!=E:
                    continue
                other=visit(left[1:],right[:i]+right[i+1:])
                for y in placements(D,tuple(yy)):
                    attach(D,x,y,other)
        else:
            D,*yy=right[0]
            attach(D,(),tuple(yy),visit((),right[1:]))
        return terms
    L=floor(core.weight(K[0][1]))
    H=ceil(weight(K[0][1],True))
    reg=visit(X,Y)
    result=tuple(sorted((L+l,H+r,saved) for size,I,l,r,z,saved in reg
                          if I&full and H+r>=z))
    visit.cache_clear()
    return result


@lru_cache(None)
def branches(t):
    return Counter(D for D,*_ in strip.root_data(t)[3])


def required(t,u,matched):
    counters=[Counter(row) for row in matched]
    largest=Counter()
    for r in counters:
        largest|=r
    return tuple(sorted((branches(u)-largest).items())),tuple(sorted((branches(t)-largest).items()))


def match(n,k,t,u,original):
    a,A,*_=strip.root_data(t)
    b,B,*_=strip.root_data(u)
    L,H=original
    reg=alternatives(k[1],t,u,n)
    if not reg:
        return None
    lo=min(l for l,r,s in reg)
    l=max(L,down(a*b*Q(lo,UNIT)**2))
    h=None
    if H is not None:
        high=max(r for j,r,s in reg)
        assert A and B
        h=min(H,up(A*B*Q(high,UNIT)**2))
        if h<l:
            return None
    left,right=required(t,u,(s for j,r,s in reg))
    return l,h,left,right


def graph(n):
    seen=set()
    table=mat.indices(n)
    for k,rows in strip.table(n):
        if k in seen:
            continue
        v=mat.reverse(k)
        seen.update((k,v))
        reverse=strip.partner_graph(n,v,table) if k!=v else rows
        left={t:{} for t in rows}
        right=left if k==v else {u:{} for u in reverse}
        count=Counter()
        for t,entries in rows.items():
            for u,entry in entries.items():
                if u<t and k==v:
                    continue
                assert entry==reverse[u][t]
                multiplicity=1 if t==u and k==v else 2
                count["original"]+=multiplicity
                got=match(n,k,t,u,entry)
                if not got:
                    count["rejected"]+=multiplicity
                    continue
                l,h,L,R=got
                count["kept"]+=multiplicity
                if l>entry[0]+Q(1,10**5):
                    count["improved_length"]+=multiplicity
                if h and h+Q(1,10**5)<entry[1]:
                    count["improved_cap"]+=multiplicity
                left[t][u]=l,h,L,R
                right[u][t]=l,h,R,L
        yield k,v,left,right,count


def domain(n):
    result=Counter()
    for k,r,lhs,rhs,stats in graph(n):
        result.update(stats)
        for gr in ([lhs] if k==r else [lhs,rhs]):
            for t,edges in gr.items():
                result["all_cells"]+=1
                if not edges:
                    result["empty_cells"]+=1
                    continue
                if len(edges)==1:
                    result["unique"]+=1
                req=None
                for u,(l,h,A,B) in edges.items():
                    assert 1<=l and (h is None or h>=l)
                    if A:
                        result["forced_extra"]+=1
                    bound=Counter(dict(A))
                    assert bound>=branches(u)-branches(t)
                    assert t[0][1]+sum(v[1]*a for v,a in A)<=n
                    req=bound if req is None else req&bound
                if req:
                    result["forced_at_cell"]+=1
    assert result["kept"]+result["rejected"]==result["original"]
    return dict(dimension=n,**result)





def measured(fixture):
    sample=fixture.example()
    F,_,dot,walls,G,V,rays,norms,actual=sample
    n=8
    seq=list(ex.sample_templates(G,V))
    measured=list(ex.measurement(sample,fixture))
    old={(p,q):(k,t,z,x,y) for (p,i,q,j),(k,t,z,x,y) in zip(seq,measured,strict=True)}
    assert len(old)==328
    tested=0
    for (p,q),(k,t,z,x,y) in old.items():
        if not k[1][0][1]:
            continue
        r,u,*_=old[q,p]
        a,A,*_=strip.root_data(t)
        b,B,*_=strip.root_data(u)
        # At a triangle the third side must be allowed to be deleted.
        # Test the induced marks, extra components and unrounded distances here.
        obs=alternatives(k[1],t,u,8,check=k[0]==1)
        assert obs,(p,q,t,u)
        c=dot(rays[p],rays[q])
        length=c*c/(norms[p]*norms[q])
        assert any((length-a*b*Q(l,UNIT)**2).sign()>=0 and
                   (not A or not B or (A*B*Q(h,UNIT)**2-length).sign()>=0) for l,h,v in obs)
        for v,w,items in zip((p,q),(t,u),required(t,u,(s for _,_,s in obs)),strict=True):
            types=strip.am.match_components(V[v],G,ex.components(n))
            have=Counter(T for T,L in types)-Counter([w[0]])
            assert have>=Counter(dict(items))
        tested+=1
    assert tested==296
    return dict(marked_orientations=tested,singleton_orientations=len(old)-tested)


def symbolic():
    """Check strict disjointness on a family of chains and equality on a fork."""
    K=((1,5,3,2,2),(5,1,2,2,2),(3,2,1,3,2),(2,2,3,1,3),(2,2,2,3,1))
    T=(("A",1),0)
    tests=accepted=0
    for n in (8,9,10):
        for r in range(4,n+1):
            for i in range((r+1)//2):
                U=(("A",r),i)
                criteria=i>=3
                alt=alternatives(K,T,U,n)
                rev=alternatives(core.sub(K,(1,0,2,3,4)),U,T,n)
                assert bool(alt)==bool(rev)==criteria,(n,r,i,alt,rev)
                if criteria:
                    assert all(not v for l,h,v in alt)
                    assert Counter(dict(required(T,U,(s for _,_,s in alt))[0]))==branches(U)
                    accepted+=1
                tests+=1
    # At the trivalent vertex of D5 the deletion of the long arm
    # leaves a three-node chain with inverse diagonal two. A label
    # four now gives equality, excluded by strict disjointness.
    D=("D",5)
    i,=[i for i,r in enumerate(mark.labels(D)) if r.count(3)==3]
    U=(D,i)
    K4=((1,4,3),(4,1,2),(3,2,1))
    assert alternatives(K4,T,U,8,False)
    assert not alternatives(K4,T,U,8,True)
    return dict(chain_comparisons=tests,chain_admissible=accepted,fork_equality_rejected=True)
