"""Use the angle and its neighbour with a common univariate moment sequence."""
from fractions import Fraction as Q
from functools import lru_cache
from .compact_distances import code,correlations,O,Z,Row


def product(a,b):
    z = [Z]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j] += x*y
    return z


def t(w):
    return 2*w/(1+w*w)


A = Q(13,25)-Q(1,18)
B = Q(13,25)+Q(1,18)


@lru_cache(None)
def supporting(k,a=A,b=B,mu=Q(9,10),r=Q(64)):
    # Moment functional y(f)=sum f(w)/(1+w^2)^2.
    assert 0<a<b<1 and 0<=k<=1 and r>0
    m = [O,Z,O]
    P = [a*b,-(a+b),O]
    P2 = product(P,P)
    U = product([-b,O],[-b,O])
    J = product([Z,2*O],U)+[Z]
    H = product(m,U)
    slope = t(a)*(a-b)**2/(1+a*a)/(t(a)-t(b))
    base = -t(b)*slope
    part = product([base,2*slope,base],m)
    rem = [x-y for x,y in zip(J,part,strict=True)]
    R = [rem[0]/P[0],rem[3]-P[1]*rem[4],rem[4]]
    assert product(P,R)==rem
    rho = sum(map(abs,R))
    # Bound P R (T_j-mu) by r P^2 and a square in T_j.
    f = [mu*x-k*y+r*h for x,y,h in zip(J,H,P2,strict=True)]+[Z]
    # y_3 has coefficient f_3-f_1-f_5. Eliminate by adding
    # a nonnegative multiple of either wP^2 or (1-w)P^2.
    def coeff(g):
        return g[3]-g[1]-g[5]
    g = product([Z,O] if coeff(f)<0 else [O,-O],P2)
    assert coeff(f)*coeff(g)<=0 and coeff(g)
    c = -coeff(f)/coeff(g)
    assert c>=0
    f = [v+c*d for v,d in zip(f,g,strict=True)]
    assert coeff(f)==0
    # y_0=m-Y-Aii/4, y_1=T/2-y_3, y_2=Aii/4,
    # y_4=Y-Aii/4, y_5=W-T/2-y_3.
    h = rho**2/(4*r)
    return (f[0]-mu*base+h*mu**2,(f[1]-f[5])/2-mu*slope,f[4]-f[0],
            (f[2]-f[0]-f[4])/4,f[5],base-2*h*mu,slope,h,k*(1+b*b))


def rows(p,D):
    L,_ = correlations(D)
    d = code(D)
    r = D[1]
    m = p.V['N_'+d]
    for i in range(r):
        tag = f'{d}_{i}'
        T,Y,W = [p.V[q+'_'+tag] for q in ('T','Y','W')]
        Aii = p.V[f'time_product_{tag}_{i}']
        for j in range(r):
            if j==i:
                continue
            key = f'{d}_{min(i,j)}_{max(i,j)}'
            Tj = p.V[f'T_{d}_{j}']
            Aij = p.V['time_product_'+key]
            Ajj = p.V[f'time_product_{d}_{j}_{j}']
            tau = m-p.V['distinct_'+key]
            vals = [m,T,Y,Aii,W,Tj,Aij,Ajj,tau]
            p.ge(f'conditional_shadow_{tag}_{j}',
                 sum((c*v for c,v in zip(supporting(L[i][j]),vals,strict=True)),Row()))
