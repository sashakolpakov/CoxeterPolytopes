"""Linear images of the common moment matrix on the sides of a simplex."""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from . import compact_angular_completion as comp,compact_angular_groups as gr
from . import compact_angular_model as am,compact_angular_walks as walks
from .compact_distances import O,Z,Row
from .compact_angular_model import join,up,down
DESCRIPTION="research/global_formulation/compact_angular_covariance.md"


def entry_tokens(U):
    return tuple(tuple(x[0] if x else 0 for x in row) for row in U)


def endpoint(U,upper):
    return tuple(tuple((1 if i==j else -1)*comp.interval(a)[int(upper!=(i==j))]
                   for j,a in enumerate(row)) for i,row in enumerate(U))


def inverse(A,B):
    """Invert the selected submatrix and extend by zeros, using row pivoting."""
    I=range(len(A))
    m=range(len(B))
    C=[[A[i][j] for j in B]+[Q(i==j) for j in B] for i in B]
    for k in m:
        if not C[k][k]:
            j=next((j for j in range(k+1,len(B)) if C[j][k]),None)
            if j is None:
                return None
            C[k],C[j]=C[j],C[k]
        s=C[k][k]
        if len(B)<len(A):
            assert s>0
        C[k]=[a/s for a in C[k]]
        for h in m:
            if h!=k and C[h][k]:
                d=C[h][k]
                C[h]=[a-d*b for a,b in zip(C[h],C[k],strict=True)]
    Z0=[[Z]*len(A) for i in I]
    for i,h in enumerate(B):
        for j,k in enumerate(B):
            Z0[h][k]=C[i][len(B)+j]
    return tuple(map(tuple,Z0))


def eval_end(U,upper):
    A=endpoint(U,upper)
    I=tuple(range(len(U)))
    M=inverse(A,I)
    assert M and all(v<=0 for row in M for v in row),(U,upper)
    ans={():tuple(tuple(-x for x in row) for row in M)}
    for B in walks.subsets(I):
        if not B or len(B)==len(I):
            continue
        N=inverse(A,B)
        if N is None:
            assert upper and len(I)==3 and len(B)==2 and U[B[0]][B[1]]==comp.TAIL
            ans[B]=None
            continue
        r=[[Z]*len(I) for i in I]
        for i in B:
            for j in B:
                r[i][j]=N[i][j]-sum((q[i][j] for E,q in ans.items() if E and set(E)<=set(B)),Z)
                assert r[i][j]>=0,(U,B,i,j,r[i][j])
        ans[B]=tuple(map(tuple,r))
    return ans


@lru_cache(8192)
def response(U):
    lo=eval_end(U,False)
    hi=eval_end(U,True)
    lo[()],hi[()]=hi[()],lo[()]
    assert all(not hi[k] or all(0<=u<=v for a,b in zip(lo[k],hi[k],strict=True)
               for u,v in zip(a,b,strict=True)) for k in lo)
    return lo,hi


def samples(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    z=next(iter(actual.values()))[1]
    delta=-dot(z,z)
    f=[-dot(z,y) for y in walls]
    cache={}
    def value(J):
        if J not in cache:
            D=fixture.inverse([[G[i][j]/2 for j in J] for i in J],F)
            l=[sum((D[i][v]*f[u] for v,u in enumerate(J)),F(0)) for i in range(len(J))]
            cache[J]=l,delta+sum((f[k]*x/2 for k,x in zip(J,l,strict=True)),F(0))
        return cache[J]
    for g,U,S,R in comp.measured_sides(G,V):
        c,h=value(R)
        b=[f[i]-sum((G[i][v]*t/2 for v,t in zip(R,c,strict=True)),F(0)) for i in S]
        assert all(v.sign()>0 for v in b)
        B=tuple(tuple(x*y/2 for y in b) for x in b)
        I=tuple(range(len(S)))
        W={}
        for J in walks.subsets(I):
            if J==I:
                continue
            a=value((*R,*(S[i] for i in J)))[1]
            W[J]=a-sum((v for E,v in W.items() if set(E)<=set(J)),F(0))
            assert W[J].sign()>=0
        assert W[()]==h
        yield F,g,U,B,W


def measured(fixture):
    groups=0
    tests=0
    for F,g,U,B,W in samples(fixture):
        groups+=1
        lo,hi=response(entry_tokens(U))
        I=tuple(range(len(U)))
        def read(M):
            return sum((B[i][j]*M[i][j] for i in I for j in I),F(0))
        assert set(W)==set(lo)
        for J,z in W.items():
            assert (z-read(lo[J])).sign()>=0
            assert hi[J] is None or (read(hi[J])-z).sign()>=0
            tests+=1
    assert groups==18
    return dict(measured_simplexes=groups,walk_moments=tests)


def domain(n):
    records=set()
    all_states=0
    modes=0
    skipped=0
    for g,U,P in comp.completions(n):
        K=entry_tokens(U)
        all_states+=1
        if K in records:
            continue
        records.add(K)
        lo,hi=response(K)
        modes+=len(lo)
        skipped+=sum(m is None for m in hi.values())
    return dict(dimension=n,states=all_states,interval_matrices=len(records),
                resulting_moments=modes,tail_excesses=skipped)
