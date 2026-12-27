"""Poincare angle sums by spherical components. Exact finite-flat arithmetic."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from math import factorial,prod,comb

from . import data

DESCRIPTION="research/global_formulation/compact_angular_curvature.md"
A1=("A",1)
I5=("I",2)
I6=("L",2)
IINF=("Z",2)
ZERO,ONE=Q(0),Q(1)


def schema(n):
    return tuple(D for D in data.finite_types() if D[1]<=n)+(I6,IINF)


def weights(D):
    """The two exceptional dihedral bins use 6 and the limit at infinity."""
    f,r=D
    G=data.graph("I" if D in (I6,IINF) else f,r)
    marks={}
    if f=="B":
        marks[r-2,r-1]=4
    if f=="F":
        marks[1,2]=4
    if f=="H":
        marks[0,1]=5
    if D in (I5,I6,IINF):
        marks[0,1]={I5:5,I6:6,IINF:7}[D]
    return {i:{j:marks.get((min(i,j),max(i,j)),3) for j in G[i]} for i in range(r)}


def tree(G,T):
    def rooted(i,parent):
        return tuple(sorted((label,rooted(j,i)) for j,label in G[i].items() if j!=parent and j in T))
    assert sum(j in T for i in T for j in G[i])==2*(len(T)-1)
    return min(rooted(i,None) for i in T)


@lru_cache(None)
def lookup(n):
    result={tree(weights(T),range(T[1])):T for T in schema(n) if T[1]<=n}
    assert len(result)==len([T for T in schema(n) if T[1]<=n])
    return result


def split(G,S):
    nodes=set(S)
    types=[]
    while nodes:
        path=[min(nodes)]
        nodes.remove(path[0])
        for i in path:
            for v in G[i]:
                if v in nodes:
                    nodes.remove(v)
                    path.append(v)
        types.append(lookup(len(path))[tree(G,set(path))])
    return tuple(sorted(types))


def order(T):
    f,r=T
    if f=="A":return factorial(r+1)
    if f=="B":return (1<<r)*factorial(r)
    if f=="D":return (1<<(r-1))*factorial(r)
    return {I5:10,I6:12,("E",6):51840,("E",7):2903040,("E",8):696729600,
            ("F",4):1152,("H",3):120,("H",4):14400}[T]


def parts(size,cap):
    if not size:
        yield ()
        return
    for x in range(1,min(size,cap)+1):
        for p in parts(size-x,x):
            yield (x,)+p


def classical(D):
    f,r=D
    assert f in "ABD"
    n=r+int(f=="A")
    hist=Counter()
    for z in (range(1) if f=="A" else range(r+1)):
        if f=="D" and z==1:
            continue
        if not z:
            zero=[]
        elif z==1:
            zero=[A1]
        elif f=="D" and z in (2,3):
            zero=[A1,A1] if z==2 else [("A",3)]
        else:
            zero=[(f,z)]
        for p in parts(n-z,n-z):
            den=factorial(z)*prod(factorial(a)**b*factorial(b) for a,b in Counter(p).items())
            assert factorial(n)%den==0
            m=factorial(n)//den
            if f!="A":
                m*=1<<(n-z-len(p))
            T=tuple(sorted(zero+[("A",i-1) for i in p if i>1]))
            hist[T]+=m
    return hist


def roots(D):
    """Signed roots in the simple basis, with each scalar encoded by a+b*phi."""
    f,r=D
    G=weights(D)
    def scalar(v,i):
        a,b=2*v[2*i],2*v[2*i+1]
        for j,m in G[i].items():
            u,w=v[2*j:2*j+2]
            if m==4:
                # Choose one end as the short simple root.
                if i>j:
                    u,w=2*u,2*w
            elif m==5:
                u,w=w,u+w
            else:
                assert m==3
            a-=u
            b-=w
        return a,b
    def reflect(i,v):
        a,b=scalar(v,i)
        return v[:2*i]+(v[2*i]-a,v[2*i+1]-b)+v[2*i+2:]
    def mark(v):
        return tuple(i for i in range(r) if v[i*2:i*2+2]!=(0,0))
    def orbit(initial):
        queue=list(initial)
        seen=set(queue)
        for v in queue:
            for i in range(r):
                w=reflect(i,v)
                if w not in seen:
                    seen.add(w)
                    queue.append(w)
        return seen
    simple=[tuple(int(j==2*i) for j in range(2*r)) for i in range(r)]
    allroots=orbit(simple)
    first=orbit([simple[0]])
    # Verify the order from a root stabilizer. Choose a dominant root.
    for v in first:
        s=[scalar(v,i) for i in range(r)]
        def sign(a,b):
            # Sign of 2a+b+b*sqrt(5).
            a=2*a+b
            if not a or not b or (a>0)==(b>0):
                return (a+b>0)-(a+b<0)
            return (1 if a>0 else -1)*(1 if a*a>5*b*b else -1)
        if all(sign(*x)>=0 for x in s):
            U=split(G,[i for i,x in enumerate(s) if x==(0,0)])
            assert len(first)*prod(map(order,U))==order(D)
            break
    else:
        raise AssertionError("No dominant root")
    def line(v):
        return max(v,tuple(-a for a in v))
    basis=sorted(set(map(line,allroots)))
    assert 2*len(basis)==len(allroots)
    pos={v:i for i,v in enumerate(basis)}
    perm=[[pos[line(reflect(i,v))] for v in basis] for i in range(r)]
    assert all(sorted(p)==list(range(len(basis))) and all(p[p[j]]==j for j in p) for p in perm)
    return [sum(1<<i for i in mark(v)) for v in basis],perm


def exceptional(D):
    """Orbit of a parabolic flat, represented by its set of normal lines."""
    G=weights(D)
    support,perm=roots(D)
    def compile(p):
        # Skip fixed roots in whole 8-bit slices, using xor for bit changes.
        tables=[]
        for k in range(0,len(p),8):
            flips=[(1<<a)^(1<<p[a]) for a in range(k,min(k+8,len(p)))]
            if not any(flips):
                continue
            t=[0]
            for a in flips:
                t.extend([x^a for x in t])
            tables.append((k,t))
        return tuple(tables)
    ops=list(map(compile,perm))
    seen={}
    counts=Counter()
    for j in range(D[1]+1):
        for T in combinations(range(D[1]),j):
            mark=sum(1<<i for i in T)
            flat=sum(1<<k for k,mask in enumerate(support) if mask&mark==mask)
            name=split(G,T)
            if flat in seen:
                assert seen[flat]==name
                continue
            seen[flat]=name
            queue=[flat]
            for h in queue:
                for op in ops:
                    b=h
                    for k,t in op:
                        b^=t[(h>>k)&255]
                    if b not in seen:
                        seen[b]=name
                        queue.append(b)
                    else:
                        assert seen[b]==name
            counts[name]+=len(queue)
    assert sum(counts.values())==len(seen)
    return counts


@lru_cache(None)
def flat_prices(D):
    if D in (I5,I6,IINF):
        end=ZERO if D==IINF else Q(1,order(D))
        return {():end,(A1,):ONE,(D,):ONE}
    N=classical(D) if D[0] in "ABD" else exceptional(D)
    Z={T:Q(m*prod(map(order,T)),order(D)) for T,m in N.items()}
    assert set(Z)=={split(weights(D),T) for j in range(D[1]+1) for T in combinations(range(D[1]),j)}
    return Z


@lru_cache(None)
def angles(D):
    r=D[1]
    K=[ZERO]*(r+1)
    for T,w in flat_prices(D).items():
        K[r-sum(v[1] for v in T)]+=w
    assert K[0]==1 and K[1]==Q(r,2)
    assert K[-1]==(ZERO if D==IINF else Q(1,order(D)))
    return tuple(K)


def multiply(a,b):
    result=[ZERO]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            result[i+j]+=x*y
    return tuple(result)


def full(items,weight):
    v=(ONE,)
    for t in items:
        v=multiply(v,weight(t))
    return v


def normalize(K):
    # (1-t)^r K(2t/(1-t)).
    r=len(K)-1
    H=[ZERO]*(r+1)
    for i,x in enumerate(K):
        for j in range(i,r+1):
            H[j]+=x*(2**i)*comb(r-i,j-i)*((-1)**(j-i))
    return tuple(H)


@lru_cache(None)
def defect(D):
    H=normalize(angles(D))
    assert H[0]==1 and H[1]==0
    return H+(ZERO,)*max(0,5-len(H))


def check_types():
    rows={}
    for D in schema(10):
        r=D[1]
        G=weights(D)
        if D[0] in "ABD" and r<=5:
            assert classical(D)==exceptional(D)
        K=angles(D)
        H=defect(D)
        assert H[2]<=0
        # Check the odd relation on a single spherical tangent cone.
        # For each J, its faces containing the vertex are indexed by subsets.
        total=[ZERO]*(r+1)
        for n in range(r+1):
            for T in combinations(range(r),n):
                u=full(split(G,T),angles)
                for i,x in enumerate(u):
                    total[i+r-n]+=(-1)**(r-n)*x
        # The cone face alternating angle sum at all flags from the apex
        # equals K(-z), by Gram for each spherical link.
        assert total==[(-1)**i*x for i,x in enumerate(K)]
        rows["".join(map(str,D))]=dict(angles=K,reduced=H,flat_types=len(flat_prices(D)))
        print("angles",D,"fourth",H[4],"classes",len(flat_prices(D)),flush=True)
    return rows


def marked(D):
    terms=defaultdict(Q)
    for T,w in flat_prices(D).items():
        rank=sum(x[1] for x in T)
        heavy=sum(x[0] in ("B","F","I","H","L","Z") for x in T)
        terms[rank,len(T),heavy]+=w
    return terms


@lru_cache(None)
def profile(U):
    S={(0,0,0):ONE}
    for D in U:
        tmp=defaultdict(Q)
        for (i,j,k),x in S.items():
            for (a,b,c),y in marked(D).items():
                tmp[i+a,j+b,k+c]+=x*y
        S=tmp
    return S


def measured(fixture):
    F,data0,dot,walls,G,V,points,norms,actual=fixture.example()
    labels={}
    for A in V:
        for i,j in combinations(A,2):
            x=-G[i][j]
            if x==0:
                continue
            assert x.sign()>0
            if x==1:
                l=3
            elif x*x==2:
                l=4
            else:
                assert x==F(Q(1,2),Q(1,2))
                l=5
            labels[i,j]=labels[j,i]=l
    graph={i:{j:labels[i,j] for j in range(len(G)) if (i,j) in labels} for i in range(len(G))}
    n=8
    support=Counter(T for A in V for j in range(n+1) for T in combinations(sorted(A),j))
    prices=defaultdict(Q)
    coeff=[ZERO]*(n+1)
    transformed=[ZERO]*(n+1)
    count=Counter()
    vertex=Counter()
    pair=Counter()
    edge=Counter()
    poly=Counter()
    proj=Counter()
    expected=set()
    for T,m in sorted(support.items()):
        r=len(T)
        d=n-r
        count[d]+=1
        U=split(graph,T)
        assert sum(D[1] for D in U)==r
        k=full(U,angles)
        for j,x in enumerate(k):
            coeff[d+j]+=(-1)**d*x
        for j,x in enumerate(normalize(k)):
            transformed[d+j]+=(-2)**d*x
        for (rank,c,h),x in profile(U).items():
            prices[n-rank,c,h]+=(-1)**d*x
        expected.add((d,len(U),sum(x[0] in ("B","F","I","H") for x in U)))
        if d==0:
            vertex.update(U)
            pair.update((a,b) for i,a in enumerate(U) for j,b in enumerate(U) if i!=j)
        if d==1:
            assert m==2
            edge.update(U)
        if d==2:
            assert m>=3
            poly.update(U)
            proj.update({i:m*v for i,v in Counter(U).items()})
    assert all(prices[k]==0 if k[0]%2 or k not in expected
               else (-1)**(k[0]//2)*prices[k]>0 for k in set(prices)|expected)
    assert all(x==sum(v for (d,c,h),v in prices.items() if d==i) for i,x in enumerate(coeff))
    assert normalize(coeff)==tuple(transformed)
    assert all(x==0 if j%2 else (-1)**(j//2)*x>0 for j,x in enumerate(coeff))
    # The coefficients of orders two, three and four use at most two occurrences.
    def single(table,j):
        return sum((m*defect(a)[j] for a,m in table.items()),ZERO)
    cross=sum((m*defect(a)[2]*defect(b)[2] for (a,b),m in pair.items()),ZERO)/2
    assert transformed[2]==4*count[2]+single(vertex,2)
    assert transformed[3]==-8*count[3]-2*single(edge,2)+single(vertex,3)
    assert transformed[4]==16*count[4]+4*single(poly,2)-2*single(edge,3)+single(vertex,4)+cross
    # Recover the edge prices independently by deleting at the vertices.
    for s,target in ((1,edge),(2,proj)):
        known=Counter()
        for D,amount in vertex.items():
            for j in range(min(s,D[1])+1):
                for T in combinations(range(D[1]),D[1]-j):
                    for a in split(weights(D),T):
                        known[a]+=amount*comb(n-D[1],s-j)
        assert known==Counter({a:(2 if s==1 else 1)*v for a,v in target.items()})
    print("face counts",dict(count),"signed volumes",list(map(str,coeff)),flush=True)
    return dict(faces=dict(count),signed_volumes=coeff,transformed=transformed,
                graded_positions=len(expected),marked_families=len(prices),
                marked={"_".join(map(str,k)):v for k,v in sorted(prices.items()) if v!=0},
                fourth_pair_charge=cross)
