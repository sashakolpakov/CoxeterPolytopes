"""One retaining component seen from the different vertices of a simplex."""
from fractions import Fraction as Q
from collections import Counter,defaultdict
from itertools import product,combinations
from functools import lru_cache
from . import compact_angular_completion as comp,compact_angular_covariance as cov
from . import compact_angular_extension as ex,compact_angular_incidence as mark
from . import compact_endpoint_reach as core,compact_angular_model as am
from .compact_distances import O,Z,Row,root
from .compact_angular_model import join,down,up
DESCRIPTION="research/global_formulation/compact_angular_branches.md"


@lru_cache(None)
def all_types(n):
    return {ex.tree(mark.labels(T)):T for T in ex.components(n) if T[1]==n}


@lru_cache(None)
def isos(A):
    """Identify a connected branch with a spherical type and all its symmetries."""
    D=all_types(len(A))[ex.tree(A)]
    model=mark.labels(D)
    choices=tuple(ii for i in range(len(A)) for ii in ex.embeddings(model,A,i))
    assert choices
    return D,choices


def encode(links,f):
    return tuple(sorted((i,f[u],m) for i,u,m in links))


@lru_cache(None)
def image(D,links):
    return D,min(encode(links,f) for f in isos(mark.labels(D))[1])


def identified(A,links):
    D,isos_A=isos(A)
    return D,min(encode(links,f) for f in isos_A)


@lru_cache(None)
def deletion(profile,h):
    D,L=profile
    J=tuple(t for t in L if t[0]!=h)
    return image(D,J) if J else None


def touched(A,J,L):
    """Profiles on the components left after erasing all marks from a component."""
    for K in ex.cparts(A,L):
        links=tuple((i,d,A[j][k]) for i,j in zip(J,L,strict=True)
                    for d,k in enumerate(K) if A[j][k]!=2)
        if links:
            assert len({i for i,u,m in links})==len(links)
            yield identified(core.sub(A,K),links)


@lru_cache(None)
def profiles(T,J,L):
    return tuple(sorted(touched(mark.labels(T),J,L)))


@lru_cache(None)
def demands(parts):
    lower,upper=Counter(),Counter()
    for J,pool in parts:
        options={profiles(T,J,L) for T,L in pool}
        a=b=Counter(next(iter(options)))
        for row in options:
            a=a&Counter(row)
            b=b|Counter(row)
        lower.update(a)
        upper.update(b)
    return lower,upper


def candidates(P):
    """A visible branch at deletion zero may have one extra contact at zero."""
    margins=[demands(parts) for parts in P]
    extra=defaultdict(set)
    for _,upper in margins[1:]:
        for D,L in upper:
            for j,v,m in L:
                if j==0:
                    extra[D].update((0,f[v],m) for f in isos(mark.labels(D))[1])
    pool=set()
    for D,L in margins[0][1]:
        pool.add((D,L))
        for x in extra[D]:
            pool.add(image(D,L+(x,)))
    for D in extra:
        for x in extra[D]:
            pool.add(image(D,(x,)))
    for c in sorted(pool):
        if all(not (a:=deletion(c,h)) or a in u for h,(_,u) in enumerate(margins)):
            yield c


@lru_cache(None)
def charge(A,profile):
    """Charge b'(-A^{-1})b/C_rr for each single-node deletion, rounded down."""
    lo,hi=cov.response(A)
    N=lo[()]
    D,L=profile
    H=mark.labels(D)
    C,E=core.inverse(H),core.inverse(H,True)
    q=[]
    for r in range(D[1]):
        b=[(i,C[v][r]*core.weight(m)) for i,v,m in L]
        value=sum((N[i][j]*x*y for i,x in b for j,y in b),Z)
        q.append(down(value/E[r][r]))
    return tuple(q)


def budget(P,candidates,cap):
    """Return possible pairs (touched rank, number of touched components).

    Counts are encoded by lower and upper margins. No complete vertex
    diagrams are constructed or retained. A nonunique margin is relaxed.
    """
    marg=tuple(map(demands,P))
    rows=tuple((h,s) for h,(_,u) in enumerate(marg) for s in sorted(u))
    lower=tuple(marg[h][0][s] for h,s in rows)
    upper=tuple(marg[h][1][s] for h,s in rows)
    cols=tuple((q[0][1],tuple(j for j,(h,t) in enumerate(rows) if deletion(q,h)==t)) for q in candidates)
    assert all(col for _,col in cols)
    @lru_cache(None)
    def possible(remain,b):
        if b<0:
            return frozenset()
        mandatory=next((j for j in range(len(rows)) if upper[j]-remain[j]<lower[j]),None)
        if mandatory is None:
            if lower==upper:
                return frozenset([(0,0)])
            # Leave all remaining degrees of freedom untouched.
            return frozenset((s,t) for s in range(b+1) for t in range(int(s>0),s+1))
        all_results=set()
        for rank,J in cols:
            if mandatory not in J or rank>b or not all(remain[j]>0 for j in J):
                continue
            new=list(remain)
            for j in J:
                new[j]-=1
            for s,t in possible(tuple(new),b-rank):
                all_results.add((s+rank,t+1))
        return frozenset(all_results)
    return possible(upper,cap),lower==upper


def check(n,U,P):
    cap=n+1-len(P)
    K=cov.entry_tokens(U)
    all_c=tuple(candidates(P))
    good=tuple(q for q in all_c if max(charge(K,q))<1)
    possibilities,exact=budget(P,good,cap)
    sizes={t+u for s,t in possibilities for u in range(int(cap>s),cap-s+1)}
    return tuple(sorted(sizes)),exact,len(all_c)-len(good)


def measured(fixture):
    F,_,dot,walls,G,V,rays,norms,actual=fixture.example()
    observations=defaultdict(list)
    n=8
    def label(i,j):
        if i==j:
            return 1
        x=-G[i][j]
        if x==0:
            return 2
        if x==1:
            return 3
        if x*x==2:
            return 4
        assert x*x==1+x
        return 5
    for g,U,S,R in comp.measured_sides(G,V):
        A=tuple(tuple(label(i,j) for j in (*S,*R)) for i in (*S,*R))
        I=tuple(range(len(S)))
        observed=tuple(touched(A,I,I))
        total=len(list(ex.cparts(A,I)))
        observations[g,U].append((total,observed))
    visits=0
    profiles_seen=0
    checks=0
    for g,U,P in comp.completions(8):
        if (g,U) not in observations:
            continue
        required=set(candidates(P))
        sizes,_,_=check(n,U,P)
        for total,real in observations[g,U]:
            assert total in sizes,(g,total,sizes)
            assert set(real)<=required
            for h,parts in enumerate(P):
                l,u=demands(parts)
                v=Counter(q for t in real if (q:=deletion(t,h)))
                assert l<=v<=u,(l,v,u)
            for t in real:
                costs=charge(cov.entry_tokens(U),t)
                assert max(costs)<1,(g,costs)
                profiles_seen+=1
                checks+=len(costs)
            visits+=1
    assert visits==18
    return dict(simplexes=visits,incident_components=profiles_seen,retained_deletions=checks)


def domain(n):
    original=Counter()
    rejected=Counter()
    kept=Counter()
    exact=Counter()
    failures=0
    sizes=Counter()
    known=0
    by_group=Counter()
    for g,U,P in comp.completions(n):
        a=len(P)-1
        original[a]+=1
        t,is_exact,bad=check(n,U,P)
        failures+=bad
        if is_exact:
            exact[a]+=1
        if not t:
            rejected[a]+=1
            continue
        kept[a]+=1
        sizes[len(t)]+=1
        by_group[g]+=1
        if len(t)==1:
            known+=1
    return dict(dimension=n,original=dict(original),unique_deletion_margins=dict(exact),
                rejected=dict(rejected),removed_profiles=failures,kept=dict(kept),groups=len(by_group),
                total=sum(kept.values()),unique_retaining_counts=known,options=dict(sizes),
                by_group=dict(by_group))
