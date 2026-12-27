"""Two exact linear substitutions in the full face and partition populations."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

from . import compact_angular_flag_groups as fg
from .compact_angular_flag_groups import combine, links, series

DESCRIPTION = "research/global_formulation/compact_angular_partition_projection.md"


@lru_cache(None)
def deletion(r, S, h):
    """Count unordered sets by choosing their last wall."""
    if not h:
        return {S: 1}
    result = Counter()
    for U, m, _, _ in fg.incoming(r)[S]:
        for R, a in deletion(r+1, U, h-1).items():
            result[R] += m*a
    assert all(a > 0 and a % h == 0 for a in result.values())
    return {R: a//h for R, a in result.items()}


@lru_cache(None)
def invariant(A):
    """Monomial expansion of the product of the Y_j in A."""
    if not A:
        return {(): 1}
    j = A[0]
    assert j in (2, 3, 4)
    terms = Counter()
    for B, a in invariant(A[1:]).items():
        for k in range(j+1):
            C = B + ((k,) if k else ()) + (1,)*(j-k)
            terms[tuple(sorted(C, reverse=True))] += a*(-1)**(j-k)*comb(j, k)
    return {B: a for B, a in terms.items() if a}


@lru_cache(None)
def odd(h):
    """h! times the coefficient at odd degree h in tanh(z/2)."""
    assert h > 0 and h % 2
    return Q(1, 2**h) - sum(Q(comb(h, j), 2**j)*odd(h-j) for j in range(2, h, 2))


def shifted(n, r, counts):
    """Check the inverse shift and express each odd column using even dimensions."""
    d = n-r
    inputs = defaultdict(list)
    for S in series.indices(r):
        for mu, m in Counter(series.subset_counts(S)).items():
            inputs[mu].append((m / series.scale(mu), S))
    for mu in series.indices(r):
        x = series.column(r, mu)
        assert combine(*((m, counts[r,S,d]) for m, S in inputs[mu])) == {x: 1}
        if d % 2:
            yield x, combine(*((m*odd(d-k), counts.get((r,S,k), {}))
                               for k in range(0,d,2) for m, S in inputs[mu]))


def populations(n, r, S, counts):
    """Singleton coefficients of P_S. No kept variable is redefined."""
    d = n-r
    p = defaultdict(Counter)
    p[(1,)*d].update(counts[r,S,0])
    for k in range(2, d+1):
        for L in links.partitions(k):
            if 1 in L:
                continue
            for B, c in invariant(L).items():
                A = B + (1,)*(d-k)
                if 1 not in A:
                    assert A == L and c == 1
                    continue
                for R, m in deletion(r, S, d-k).items():
                    p[A][fg.vertex(n-k,R,L)] += m*c
    assert set(p) == {A for A in links.partitions(d) if 1 in A}
    for A, row in p.items():
        yield fg.vertex(r,S,A), {x: v for x, v in row.items() if v}


def substitutions(n):
    counts = series.transfers(n, False)
    caps = fg.corner_caps(n, counts)
    seeds = {
        "near": {S: combine(*((a, counts[n,R,0]) for R, _, a, _ in fg.incoming(n-1)[S]))
                 for S in series.indices(n-1)},
        "direct": {S: combine(*((a, v) for _, a, v in caps[S])) for S in series.indices(n-2)},
        "quad": {S: fg.block("quad",n-2,S) for S in series.indices(n-2)},
    }
    result, stats = {}, Counter()

    def put(kind, x, q):
        assert x not in result and x not in q
        result[x] = q
        stats[kind] += 1

    for d in range(n+1):
        r = n-d
        for x, q in shifted(n, r, counts):
            put("odd", x, q)
        for S in series.indices(r):
            if d >= 2:
                for x, q in populations(n, r, S, counts):
                    put("singleton", x, q)
            for kind, k in (("near",1), ("direct",2), ("quad",2)):
                if d < k or (d == k and kind == "quad"):
                    continue
                q = combine(*((m, seeds[kind][R]) for R,m in deletion(r,S,d-k).items()))
                put(kind, fg.tag(kind,r,S), q)
    assert all(result.keys().isdisjoint(row) for row in result.values())
    return result, dict(stats)


def image(row, subs):
    """Simultaneous substitution, retaining constants and every tiny coefficient."""
    if subs.keys().isdisjoint(row):
        return row
    out = {}
    for x, a in row.items():
        if x not in subs:
            out[x] = out.get(x, 0) + a
        else:
            for y, c in subs[x].items():
                out[y] = out.get(y, 0) + a*c
    return {x: v for x, v in out.items() if v}
