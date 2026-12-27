"""Rebuild the no-descent chain prices without the manuscript's multipliers."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
import json
import sys
import os

from check_extremal_vertex_transfer import root, half_angle, cosine_squared

TEX = "c44ca732f172292f23185d70df26cb50c4e7ebaf990b49c63efef73d59b25acc"
S = 10**8


def pair(N, i, omit):
    j = i+1
    d, e, c = Q(2*i*(N-i), N), Q(2*j*(N-j), N), Q(2*i*(N-j), N)
    k2 = cosine_squared(N, i, j)
    k = root(k2)
    def avg(a,b):
        return max(a+b, (1+k)*max(a,b))/2
    polygon = (1+k)*(1+k-root(2-2*k, True))/(4*root(k2, True))
    a0 = (d+e+2*c)/4-1
    both = avg(half_angle(4*a0*d/(d+c)**2), half_angle(4*a0*e/(e+c)**2))
    forward = avg(half_angle(k2) if i <= 2 else k, 1-root(1/e, True))
    reverse = avg(half_angle(k2) if N-j <= 2 else k, 1-root(1/d, True))
    return min(polygon, both, reverse, 1 if omit == i else forward)


def chain(r, left=0, right=0):
    N = r+1
    inds = list(range(1, 1+min(10,(r-1)//2)))
    q = [(pair(N,i,left)+pair(N,i,right))/2 for i in inds]
    mat = [[sum(root(cosine_squared(N,a,b), True)
                for a in (i,i+1) for b in (j,j+1,N-j,N-j-1))/4
            for j in inds] for i in inds]
    assert mat == [list(c) for c in zip(*mat)]
    # Deterministic construction of a nonnegative rational square support.
    # Correctness needs only the inequality below, never convergence.
    w = [Q(0)]*len(q)
    for sweep in range(65):
        for a,row in enumerate(mat):
            v = q[a]-sum(w[b]*row[b] for b in range(len(w)) if b != a)
            w[a] = Q(max(0, (S*v)//row[a]), S)
    linear = 4*sum(a*b for a,b in zip(w,q,strict=True))
    square = 2*sum(a*b*k for a,row in zip(w,mat,strict=True)
                   for b,k in zip(w,row,strict=True))
    floor = (linear-square)*S//1
    assert min(w) >= 0 and Q(floor,S) > min(Q(1),Q(r,21)), (r,left,right,floor)
    return dict(rank=r, omissions=[left,right], weights=[int(x*S) for x in w], lower=floor)


def run(source, dest):
    with ZipFile(source) as z:
        tex = z.read('main_2.tex')
    assert sha256(tex).hexdigest() == TEX
    src = tex.decode()
    labels = ['edge:sec:comparison','ext:eq:coupled','three:sub:coxeter-faces','three:eq:height',
              'three:prop:cycle','three:eq:four','three:lem:long','three:tab:measure',
              'three:eq:seed','three:lem:exception','audit:forestinitial']
    lines = {k:src[:src.index('\\label{'+k+'}')].count('\n')+1 for k in labels}
    short = []
    for r, t2 in enumerate([Q(1,5),Q(1,4),Q(1,3)], 1):
        one = half_angle(t2)**2
        ordinary = 2*r*one/(r+1)
        loss = one if r>1 else Q(0)
        assert ordinary > Q(r,21) and loss >= Q(r-1,21)
        short.append((r, int(ordinary*S), int(loss*S)))
    checks = [chain(r) for r in range(4,21)]
    checks += [chain(21,a,b) for a in (1,2) for b in (1,2)]
    checks.append(chain(22))
    # The rank-flow dual at unit mass uses one rank price and one loss price.
    assert all(Q(row['lower'],S) >= min(Q(1),Q(row['rank'],21)) for row in checks)
    assert Q(22-1,21) == 1 and Q(22-1,6)>3
    assert 26-4 == 22 and 26-2 == 24 and 25-2 == 23
    names = ['scripts/check_rank_flow_tail.py','scripts/check_extremal_vertex_transfer.py',
             'research/global_formulation/rank_flow.md']
    record = dict(status="NO_DESCENT_TAIL_ARITHMETIC_PASSED", scale=S, short=short,
                  chains=checks, start=22, last_row_valid_for_all_ranks_at_least=22,
                  normalized_no_descent_dual=dict(rank="1/21",exception_penalty="1/21"),
                  terminal_dimensions=list(range(22,26)), manuscript_sha256=TEX,
                  source_labels=lines, conditional_on_local_geometry=True,
                  source_bindings={n:sha256(Path(n).read_bytes()).hexdigest() for n in names})
    with Path(dest).open('x') as f:
        json.dump(record, f, indent=2)
        f.write('\n')
    print(record['status'], 'r=21 floors', [k['lower'] for k in checks if k['rank']==21],
          'r>=22', checks[-1]['lower'], 'scale', S)


if __name__ == '__main__':
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Run under the shared research watchdog with assertions')
    run(*sys.argv[1:])
