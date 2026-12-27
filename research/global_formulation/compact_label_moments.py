"""Moment inequalities for all Coxeter angles and the unbounded dotted interval.

Use one 8 by 8 matrix for each pair of distinct axes. The optional finite
selection keeps every angle. separate() checks all the angle inequalities
on rational data for the two products. No geometric realization is inferred.
"""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from math import factorial
from .compact_distances import O,Z,Row,code,correlations


@lru_cache(None)
def endpoints(m,terms=4):
    # m=1 represents a common opposite. m>=2 gives cos(pi/m).
    if m in (1,2,3):
        a = {1:-O,2:Z,3:O/2}[m]
        return a,a
    assert isinstance(m,int) and m>=4 and terms>=2
    n = 2*terms
    def atan(x,k):
        return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(k))
    def cosine(x,k):
        return sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(k))
    lo = 16*atan(O/5,n)-4*atan(O/239,n+1)
    hi = 16*atan(O/5,n+1)-4*atan(O/239,n)
    # Round the arguments outwards before taking their powers.
    scale = 10**(n+5)
    a,b = Q(lo*scale//1,scale*m),Q(-(-hi*scale//1),scale*m)
    l,h = cosine(b,n),cosine(a,n+1)
    return Q(l*scale//1,scale),Q(-(-h*scale//1),scale)


def separate(qq,qh,hh):
    """Return a rational violated interval, or None after a full check."""
    qq,qh,hh = map(Q,(qq,qh,hh))
    if min(qq,hh)<0 or qh*qh>qq*hh or qh < -hh:
        raise ValueError('Check the product Gram and its lower support first')
    if not hh or qh>=hh:
        return
    mu = qh/hh
    if mu in (-O,Z,O/2):
        return
    def less(m):
        n = 3
        while True:
            l,h = endpoints(m,n)
            if h<mu or l>mu:
                return h<mu
            n *= 2
    i,j = 1,2
    while less(j):
        i,j = j,2*j
    while i+1<j:
        k = (i+j)//2
        if less(k):
            i = k
        else:
            j = k
    n = 3
    while True:
        l,a = endpoints(i,n)
        b,h = endpoints(j,n)
        if qq-(l+h)*qh+l*h*hh>=0:
            return
        if a<mu<b and qq-(a+b)*qh+a*b*hh<0:
            return i,a,b
        n *= 2


def gap(M,k,a,b):
    u,v = {0:-k,5:O,6:-a,7:-O},{0:-k,5:O,6:-b,7:-O}
    return sum((r*s*M[i][j] for i,r in u.items() for j,s in v.items()),Row())


def strict(p,tag,m,A,B,C):
    # A common bottom entry can majorize the three individual
    # Cauchy bounds. It need not be uniformly bounded on chambers.
    z = p.var('pair_endpoint_'+tag)
    for label,u,v in (('positive',C,m),('compact',A-2*B+C,m),
                       ('first',B+C,A+2*B+C)):
        p.psd(f'pair_endpoint_{label}_{tag}',[[u,v],[v,z]])


def pair(p,D,i,j,labels=range(1,6)):
    assert 0<=i<j<D[1]
    d = code(D)
    L,U = correlations(D)
    k = L[i][j]
    bound = (1 if D[1]==p.n else 2)/min(map(min,L))**2
    tag = f'{d}_{i}_{j}'
    def v(n):
        return p.V[n+'_'+tag]
    def diag(n,u):
        return p.V[f'{n}_product_{d}_{u}_{u}']
    m = p.V['N_'+d]
    A,B = diag('time',i),diag('time',j)
    C,E = m+diag('normal',i)-A,m+diag('normal',j)-B
    # (1,t,u,l,r,t*u,l*r,V_i.V_j-k)
    old = {(0,0):m,(1,1):A,(2,2):B,(3,3):C,(4,4):E,
           (0,5):v('time_product'),(1,2):v('time_product')}
    for z,f in ((1,'T'),(3,'wall_scale')):
        for c,w in enumerate((i,j)):
            old[0,z+c] = p.V[f'{f}_{d}_{w}']
    M = [[None]*8 for _ in range(8)]
    for x in range(8):
        for y in range(x,8):
            w = old.get((x,y))
            if w is None:
                w = M[0][6] if (x,y)==(3,4) else p.var(f'pair_moment_{tag}_{x}_{y}')
            M[x][y] = M[y][x] = w
    p.psd('pair_gram_'+tag,M)
    r = v('transverse')+p.V[f'transverse_{d}_{j}_{i}']+v('normal_product')
    p.ge('pair_offset_low_'+tag,M[0][7]-r)
    p.ge('pair_offset_high_'+tag,r+(U[i][j]-k)*m-M[0][7])
    p.ge('pair_offset_square_'+tag,(bound-k)*M[0][7]-M[7][7])
    for x,y,z,h in ((1,2,5,O),(3,4,6,bound)):
        for a,b in ((x,y),(y,x)):
            q = h*M[0][a]-M[b][z]
            p.psd(f'pair_range_{tag}_{a}',[[h*m-M[b][b],q],[q,h*M[a][a]-M[z][z]]])
    A = gap(M,k,Z,Z)
    B = M[5][6]-k*M[0][6]-M[6][7]
    C = M[6][6]
    p.ge('pair_shared_limit_'+tag,B+C)
    strict(p,tag,m,A,B,C)
    for r in labels:
        a,b = endpoints(r)[1],endpoints(r+1)[0]
        if a<b:
            p.ge(f'pair_gap_{tag}_{r}',gap(M,k,a,b))
    return M


def rows(p,D):
    for i,j in combinations(range(D[1]),2):
        pair(p,D,i,j)


def scalar(p,D,i,j,tag,a,b,t,u,v,w):
    """A linear exclusion on the original variables, for a fixed inner gap.

    The pair (a,b) is a checked subinterval of the forbidden interval.
    t,u are trial times and v,w are trial scales, all nonnegative.
    """
    assert Z<=a<b<=O and Z<=t<=O and Z<=u<=O
    n = 4
    while True:
        z,x = endpoints(tag,n)
        y,h = endpoints(tag+1,n)
        if x<=a and b<=y:
            break
        if z>a or b>h:
            raise ValueError('Invalid label interval')
        n *= 2
    L,U = correlations(D)
    k = L[i][j]
    h = (1 if D[1]==p.n else 2)/min(map(min,L))**2
    assert min(v,w)>=0 and max(v,w)**2<=h
    c = min(t*u-k-a*v*w,b*v*w-t*u+k)
    if c<=0:
        return
    d = code(D)
    m = p.V['N_'+d]
    def squares(i,x,y):
        t = p.V[f'T_{d}_{i}']
        l = p.V[f'wall_scale_{d}_{i}']
        return (1+x*x+y*y)*m+p.V[f'normal_product_{d}_{i}_{i}']-2*x*t-2*y*l
    residual = (U[i][j]-k)*m+p.V[f'transverse_{d}_{i}_{j}']+p.V[f'transverse_{d}_{j}_{i}']
    residual += p.V[f'normal_product_{d}_{i}_{j}']
    value = (2+2*b*b*h)*(squares(i,t,v)+squares(j,u,w))+2*c*residual-c*c*m
    p.ge(f'pair_scalar_{d}_{i}_{j}_{tag}',value)
    return value
