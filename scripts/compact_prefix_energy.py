"""Projection to the Coxeter face remaining after removing a terminal subdiagram."""
from fractions import Fraction as Q
from compact_wall import O,Z,S,up,low,angle
from compact_active_set import active
from compact_light_end import Metric


# Universal component floors with no external rank required.
BASE = {3:Q('.298'),4:Q('.492'),5:Q('.586'),6:Q('.633'),7:Q('.705'),
        8:Q('.773'),9:Q('.85'),10:Q('.90')}


def allowed(D,k):
    if D.kind[0] not in 'BD':
        return False
    j = D.r-k
    return j>=2 if D.kind[0]=='B' else j==4 or j>=6


def matrix(D,k,rho,b):
    # In the order along the simple stem, normals before k live in the
    # initial subspace, the kth normal is divided equally and the rest
    # are in the orthogonal complement.
    assert allowed(D,k) and 0<rho and 0<b<D.E
    f = 1+rho*(D.E-b)/D.E
    back = f/(1+rho)
    n = D.r
    order = getattr(D,'order',list(range(n)))
    canonical = list(range(n)) if D.kind[0]=='B' else list(range(n-1,2,-1))+[0,1,2]
    pos = [canonical.index(i) for i in order]
    signs = [f if i<k-1 else (f+back)/2 if i==k-1 else back for i in pos]
    G = [[up(signs[i]) if i==j else 0 for j in range(n)] for i in range(n)]
    for i,j,m in D.edges:
        x = angle(m)*(f if max(pos[i],pos[j])<k else back)
        a,c = low(x.l),up(x.u)
        G[i][j] = G[j][i] = -a
        G[i][i] += c-a
        G[j][j] += c-a
    return G


def restrict(D,original,extra=None):
    candidates = dict(BASE)
    if extra:
        candidates.update(extra)
    methods = []
    for k in sorted(candidates,reverse=True):
        b = candidates[k]
        if not allowed(D,k) or b>=D.E or b*D.r<=D.E*k:
            continue
        # Increasing powers only affect the selection of valid weights.
        for rho in (Q(1),Q(1,4),Q(4)):
            G = matrix(D,k,rho,b)
            methods.append((k,rho,active(Metric(G,False))))
    D.pre_hits = {}
    def estimate(rows,steps=28,limit=O):
        rows = tuple(rows)
        b = original(rows,steps,limit)
        if b>=min(limit,D.E):
            return b
        for k,t,test in methods:
            if test(rows,steps,D.E)>=D.E:
                D.pre_hits[k,t] = D.pre_hits.get((k,t),0)+1
                return D.E
        return b
    return estimate
