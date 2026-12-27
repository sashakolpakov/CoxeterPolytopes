"""Disjoint-face packings and projected ranks on the existing first differences."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, gcd

from . import compact_angular_integer_growth as integer
from . import compact_angular_pooled_growth as geometry
from .compact_angular_near_walls import class_key, join

DESCRIPTION = "research/global_formulation/compact_angular_face_stresses.md"
SUPPLEMENTS = tuple(sorted({
    integer.DESCRIPTION, *integer.SUPPLEMENTS,
    *("research/global_formulation/compact_angular_"+f for f in (
        "integer_growth.py", "separating_faces.md", "product_counts.md",
        "surplus.md", "four_three.md", "disjoint_child.md", "eleven.md", "links.md")),
}))

# (exceptional degree, exponential rate, ordinary projected rank, tangent)
RATES = {8:(9,3,2,20), 9:(11,2,3,19), 10:(13,2,4,21)}


def stress_prices(d):
    _,_,R,q = RATES[d]
    slope = R*(2*q-2*d-1)
    coefficients = (q*q+2*R, slope, (slope+R*d)*(d+1))
    divisor = gcd(*coefficients)
    return tuple(c//divisor for c in coefficients)


def face_coefficient(d,s,j):
    return sum(comb(h,d-s) for h in range(j,d-j+1))


def neighboring(d,k,j):
    return sum(comb(r,k)*comb(k,r-k)*face_coefficient(d,r,j) for r in range(k+1,2*k+1))


def flags(d):
    if d in RATES:
        a,u,v = stress_prices(d)
        yield "projected_rank", [-v,-u,a]
    for i in range(2,(d-1)//2+1):
        for k in range(1,min(i,d-2*i,d-i-4)+1):
            # q approximates a closed neighborhood size. The argument
            # holds for all positive integer q, including these choices.
            choices = {1:(2*d+1,4*d,2*geometry.degree(d)+1),
                       2:(3*d*(d-1),12*d*(d-1)),3:(2000,20000)}[k]
            for q in choices:
                yield join("disjoint",k,i,q), [
                    q*(q+1)*int(j==i)-2*q*face_coefficient(d,k,j)+neighboring(d,k,j)
                    for j in range(d//2+1)]


def rows(n):
    assert n in (8,9,10)
    for d in range(7,n+1):
        for tag,coefficients in flags(d):
            for b in range(3,d+1):
                c = list(coefficients)
                if b < d:
                    c[0] += c[1]*(b-1)
                    c[1] = 0
                # Omit tautologies on nonnegative variables.
                if min(c) >= 0:
                    continue
                divisor = gcd(*c)
                for m in range(d,n+1):
                    yield "ge",join("stress",tag,m,d,b), {
                        class_key(n,m,d,b,j):a//divisor for j,a in enumerate(c) if a}


def control(fixture):
    assert [stress_prices(d) for d in (8,9,10)] == [
        (202,23,279),(367,57,840),(449,84,1364)]
    for d,(a,rate,R,q) in RATES.items():
        if d != 10:
            assert Q((R-1)*rate*q*q,rate+a) >= R*(2*q-a-1)+R*(rate-1)*a
        else:
            assert all(Q(2*(3 if p==1 else 4)*q*q,14+p) >= 4*(2*q-p)
                       for p in range(1,15))
    for d in (9,10):
        for j in range(d//2+1):
            total = comb(d,2)*face_coefficient(d,2,j)+(d-1)*(j==3)+int(j==4)
            assert neighboring(d,2,j)<=6*total
            if j>=2:
                assert neighboring(d,2,j)==6*total
        assert geometry.chamber_limit(d,3) <= {9:174,10:343}[d]
    for d in range(7,11):
        for i in range(2,(d-1)//2+1):
            for k in range(1,min(i,d-2*i,d-i-4)+1):
                assert 1<=k<=i and 2*i<=d-k and i+4<=d-k
                # Count ordered distinct k-sets with union every r-set.
                for r in range(k+1,2*k+1):
                    S = set(range(r))
                    assert sum(set(A)|set(B)==S for A in combinations(S,k)
                               for B in combinations(S,k)) == comb(r,k)*comb(k,r-k)

    # Recover values without using any polar moments of the LP.
    vertices = fixture.example()[5]
    faces = {I for v in vertices for I in geometry.subsets(v)}
    supports = {R for R in faces if len(R)<=1}
    data = Counter()
    checks = 0
    for R in supports:
        d = 8-len(R)
        family = {I-R for I in faces if R<=I}
        f = Counter(d-len(I) for I in family)
        g = geometry.differences(d,f)
        assert all(f[d-s]==sum(face_coefficient(d,s,j)*x for j,x in enumerate(g))
                   for s in range(d+1))
        for k in range(1,3 if d==8 else 2):
            layer = [A for A in family if len(A)==k]
            actual = sum(A!=B and (A|B) in family for A in layer for B in layer)
            assert actual==sum(neighboring(d,k,j)*x for j,x in enumerate(g))
        for _,c in flags(d):
            assert sum(a*x for a,x in zip(c,g))>=0
            checks += 1
        b = min(d,g[1]+1)
        if b>=3:
            for S in geometry.subsets(R):
                for j,x in enumerate(g):
                    data[class_key(8,8-len(S),d,b,j)] += x
    tests = list(rows(8))
    assert tests and all(sum(a*data[k] for k,a in row.items())>=0 for _,_,row in tests)
    return dict(rows=len(tests),variables=0,h8_faces=len(supports),pointwise_checks=checks,
                rank_prices={str(d):stress_prices(d) for d in RATES},
                ordinary_and_unit_support_coefficients=True,independent_geometric_review="pending")
