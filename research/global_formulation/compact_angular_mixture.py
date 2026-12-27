"""Compare normalized inequalities simultaneously in the spherical component."""
from fractions import Fraction as Q
from itertools import combinations
from . import compact_angular_quadratic as initial
from .compact_angular_quadratic import product,dot,Z,O,root,tail

DESCRIPTION="research/global_formulation/compact_angular_mixture.md"
GRID=10**8


def scaled(T,r):
    out=[]
    for i in range(T[1]):
        v=[]
        for entry in initial.contacts(T,i):
            a=root(entry[-1])
            assert a>0
            v.append(tuple(-int((-GRID*q/a)//1) for q in initial.upper_vector(T,i,r,entry)))
        out.append(tuple(v))
    return tuple(out)


def times(u,v):
    return sum(a*b for a,b in zip(u,v,strict=True))


def weights(W,B):
    # Suggest only. The quotient below is evaluated on the full family.
    U=[s[0] for s in W]
    I=range(len(U))
    K=[[float(Q(times([times(a,w) for a in B],v),2*GRID**2)) for v in U] for w in U]
    t=[0.]*len(U)
    for _ in range(140):
        for i in I:
            t[i]=max(0.,(1-sum(t[j]*K[i][j] for j in I if j!=i))/K[i][i])
    return [int(x*GRID) for x in t]


def check(T,r):
    n=T[1]
    if n==1:
        return dict(bound=Z)
    W=scaled(T,r)
    G=tail.data(T)[1]
    B=[[int(2*v) for v in u] for u in G]
    assert all(2*v==int(2*v) for u in G for v in u)
    z=weights(W,B)
    S=sum(z)
    assert min(z)>=0 and S>0
    I=range(n)
    V=[sum(z[i]*W[i][0][j] for i in I) for j in I]
    U=[times(v,V) for v in B]
    base=times(U,V)
    D=[[[z[i]*(p-q) for p,q in zip(w,W[i][0],strict=True)] for w in W[i]] for i in I]
    X=[[[times(y,v) for y in B] for v in Z0] for Z0 in D]
    own=[[2*times(U,v)+times(e,v) for v,e in zip(Y,E,strict=True)] for Y,E in zip(D,X,strict=True)]
    pairs=list(combinations(I,2))
    tables={}
    costs={}
    for i,j in pairs:
        table=[[times(k,l) for l in D[j]] for k in X[i]]
        tables[i,j]=table
        costs[i,j]=[max(s) for s in table]
        costs[j,i]=[max(s) for s in zip(*table,strict=True)]
    def totals(i):
        return [x+sum(costs[i,j][a] for j in I if j!=i) for a,x in enumerate(own[i])]
    def value():
        for i,j in pairs:
            for a,s in enumerate(tables[i,j]):
                assert all(2*x<=costs[i,j][a]+costs[j,i][b] for b,x in enumerate(s))
        return base+sum(max(totals(i)) for i in I)
    Vals=[value()]
    for t in range(4):
        for i,j in (pairs if t%2==0 else reversed(pairs)):
            L=[x-y for x,y in zip(totals(i),costs[i,j],strict=True)]
            R=[x-y for x,y in zip(totals(j),costs[j,i],strict=True)]
            q=[[2*v+L[a]+R[b] for b,v in enumerate(s)] for a,s in enumerate(tables[i,j])]
            costs[i,j]=[(max(row)+1)//2-x for row,x in zip(q,L,strict=True)]
            costs[j,i]=[max(row)//2-y for row,y in zip(zip(*q,strict=True),R,strict=True)]
        Vals.append(value())
        assert Vals[-2]>=Vals[-1]>=base>0
        if Vals[-1]==base:
            break
    p=2*GRID**2*S*S
    return dict(bound=Q(p,Vals[-1]),initial=Q(p,Vals[0]),reference_only=Q(p,base),
         prices=Vals,weights=z,rows=list(map(len,W)),pairs=sum(len(W[i])*len(W[j]) for i,j in pairs))


def report(rates):
    results={}
    for d in range(1,11):
        for T in tail.types(10,d):
            entries=[check(T,r) for r in rates]
            if d>=4:
                print(T,*[round(float(v["bound"]),6) for v in entries],flush=True)
            results[T]=entries
    rank={}
    for n in (9,10):
        data=[]
        for j,r in enumerate(rates):
            prices={}
            for T,Q1 in results.items():
                if T[1]>n:
                    continue
                P=Q1[j]["bound"]
                b=initial.radial(n-T[1],r)**2
                if (P>=1 and b<1) or P>1:
                    prices[T]=O
                elif b==1:
                    prices[T]=Z
                else:
                    prices[T]=P*(1-b)/(1-P*b)
            minimum=tail.minimum(n,prices)
            data.append(dict(rate=r,prices={t[0]+str(t[1]):v for t,v in prices.items()},
                          lowest=minimum[n]))
        rank[str(n)]=data
    return dict(samples=rates,components={t[0]+str(t[1]):L for t,L in results.items()},charges=rank)
