"""Check every local contradiction from the compact geometric data alone."""
from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

DIGEST = '9a5a77f04f49540b9599df257520643f1ee2d088ad429d8b1a0113c26b210aba'


def dot(x, y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def solve(A, rhs):
    """Rational elimination with row exchanges, including a bordered matrix."""
    M = [r+[t] for r,t in zip(A,rhs,strict=True)]
    n = len(M)
    for i in range(n):
        j = next(j for j in range(i,n) if M[j][i])
        M[i], M[j] = M[j], M[i]
        for j in range(i+1,n):
            scale = M[j][i]/M[i][i]
            M[j] = [x-scale*y for x,y in zip(M[j],M[i],strict=True)]
    x = [Q(0)]*n
    for j in reversed(range(n)):
        x[j] = (M[j][-1]-dot(M[j][:-1],x))/M[j][j]
    assert [dot(row,x) for row in A] == rhs
    return x


def check(path):
    assert sha256(path.read_bytes()).hexdigest()==DIGEST
    counts, names, equal, orders = Counter(), set(), [], Counter()
    with gzip.open(path,'rt') as f:
        for line in f:
            kind,n,name,indices,B,b,G = json.loads(line)
            B,b,G = Q(B),list(map(Q,b)),[list(map(Q,row)) for row in G]
            assert len(G)==len(b)==len(indices)>0
            assert G==[list(row) for row in zip(*G,strict=True)]
            assert (kind,name) not in names
            names.add((kind,name))
            ideal = kind=='ideal'
            if ideal:
                assert B==0
                e = [Q(1)]*len(b)
                A = [row+[Q(1)] for row in G]+[e+[Q(0)]]
                *w,mu = solve(A,b+[Q(1)])
                assert sum(w)==1
            else:
                w,mu = solve(G,b),Q(0)
            assert min(w)>=0
            cost = dot(b,w)
            norm = dot(w,[dot(row,w) for row in G])
            assert norm==cost-mu and norm>=0
            h = B-2*cost+norm
            assert h==B-cost-mu<=0, name
            if h==0:
                equal.append([n,name])
            counts[kind,n]+=1
            orders[len(b)-int(ideal)]+=1
    assert len(names)==5706 and counts['ideal',0]==98
    for k,expected in [('connected',[75,56,59,69]),('disconnected',[54,173,46,40]),
                       ('ideal',[3821,819,316,80])]:
        assert [counts[k,n] for n in range(22,26)]==expected
    return dict(status='GEOMETRIC_COMPARISONS_VERIFIED', systems=len(names), exact_zeros=equal,
                orders=dict(sorted(orders.items())), geometry_sha256=DIGEST,
                checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                conditional_on_geometric_coverage=True)


if __name__=='__main__':
    if not __debug__ or not os.getenv('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the serial scientific watchdog with assertions')
    print(json.dumps(check(Path(sys.argv[1])),indent=2))
