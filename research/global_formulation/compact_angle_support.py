"""One quadratic comparison across the full missing-angle interval."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from .compact_distances import Z,O,code,types,up,down,root,correlations


def cubic(a,b,u,r):
    # Variable v=(x-a)/(b-a) in [0,1]. Test nonnegativity of
    # 3(r(b+x)+x-a)(r(1-2u+x^2)-(x-a)(b-x))-4r(x-a).
    d = b-a
    p0,p1 = r*(a+b),(r+1)*d
    q0,q1,q2 = r*(1-2*u+a*a),2*r*a*d-d*d,(r+1)*d*d
    A = 3*p0*q0
    B = 3*(p0*q1+p1*q0)-4*r*d
    C = 3*(p0*q2+p1*q1)
    D = 3*p1*q2
    return A,A+B/3,A+(2*B+C)/3,A+B+C+D


def nonnegative(c,steps=4):
    # de Casteljau bisection on this polynomial only.
    if min(c)>=0:
        return True
    a,b,x,y = c
    if not steps or min(a,y)<0:
        return False
    l,m,u = (a+b)/2,(b+x)/2,(x+y)/2
    i,j = (l+m)/2,(m+u)/2
    h = (i+j)/2
    return nonnegative((a,l,i,h),steps-1) and nonnegative((h,j,u,y),steps-1)


@lru_cache(None)
def comparison(k,u):
    a,b = up(root(u,True)),down(root((1+2*k)/3))
    if not 0<a<b<1 or a*a<u or 3*b*b>1+2*k:
        return
    # Orthogonal case, tilt case, resp. oblique endpoint of the gap.
    r = max((b-a)/(2*a),(b-a)**2/(4*(1-a)*(1-b)),
            (b-a)*(4/(3*(1-2*u+b*b))-1)/(2*b) if 1-2*u+b*b>0 else O)
    # Every proposed coefficient has a separate sign check.
    for t in (r,r+Q(1,3000),max(r,Q(1,12)),r+Q(1,40),r+1):
        if nonnegative(cubic(a,b,u,t)):
            assert 2*a*t>=b-a and 4*(1-a)*(1-b)*t>=(b-a)**2
            return a,b,t


def rows(p,D):
    d = code(D)
    L,U = correlations(D)
    m = p.V['N_'+d]
    count = 0
    for i,j in combinations(range(D[1]),2):
        triple = comparison(L[i][j],U[i][j])
        if triple is None:
            continue
        a,b,r = triple
        def diag(name,i):
            return p.V[f'{name}_product_{d}_{i}_{i}']
        v = diag('time',i)+diag('time',j)
        w = diag('normal',i)+diag('normal',j)
        q = p.V[f'time_product_{d}_{i}_{j}']
        x = p.V[f'T_{d}_{i}']+p.V[f'T_{d}_{j}']
        p.ge(f'angle_support_{d}_{i}_{j}',(1+r)*v+2*(1-r)*q-2*(a+b)*x+4*a*b*m+12*r*w)
        count += 1
    return count
