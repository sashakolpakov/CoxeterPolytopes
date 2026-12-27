"""Extra Gram tests at the lower-energy end of a spherical A-chain."""
from fractions import Fraction as Q
from compact_wall import Local,O,Z,S,low,up


class Metric:
    image = Local.image
    estimate = Local.estimate

    def __init__(self,M,native):
        self.r = len(M)
        self.dmin = M
        if native:
            from compact_row_choice import accelerator
            self.estimate = accelerator(self)


def diagonal(N,k,t):
    # Dual squared norm of a row in the weighted, zero-sum subspace.
    # The tridiagonal part comes from the old simple differences.
    v = [1/(1+t) if i<k else 1/(1-t) for i in range(N)]
    M = [[0]*(N-1) for i in range(N-1)]
    for i in range(N-1):
        a = v[i]+v[i+1]-(v[i]-v[i+1])**2/sum(v)
        M[i][i] += up(a/2)
        if i:
            b,c = low(v[i]/2),up(v[i]/2)
            M[i][i-1] = M[i-1][i] = -b
            M[i-1][i-1] += c-b
            M[i][i] += c-b
    return M


def light(D,native,metrics=(Q(1,2),)):
    if D.kind[0]!='A':
        raise ValueError('End reversal requires an A-chain')
    N = D.r+1
    k = N//2
    both = [Metric(diagonal(N,k,t),native) for t in metrics]
    first = Metric([[S*int(i==j) for j in range(k)] for i in range(k)],native)
    original = D.estimate
    cache = {}
    def uncenter(y):
        if y in cache:
            return cache[y]
        c = max(-((-y[i])//(N-i-1)) for i in range(k-1,N-1))
        v = (0,)+y[:k-1]+((N-k)*c,)
        row = tuple(v[i+1]-v[i]+c for i in range(k))
        if len(cache)>200000:
            cache.clear()
        cache[y] = row
        return row
    def price(rows,steps=28,limit=O):
        rows = list(rows)
        b = original(rows,steps,limit)
        if b<limit:
            y = [(uncenter(row),2*rhs) for row,rhs in rows]
            b = max(b,first.estimate(y,steps,limit))
        for metric in both:
            if b>=limit:
                break
            b = max(b,metric.estimate(rows,steps,limit))
        return b
    D.estimate = price
    D.light = k
    D.prefix_cap = [min(D.E,D.E*N/(2*(N-i-1))) for i in range(N-1)]
    return D
