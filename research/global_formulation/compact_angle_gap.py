"""The forbidden open interval between a right angle and label three."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from .compact_distances import O,Z,root,up,down,code,types,correlations
from .compact_transverse import witness

def boxes(k,u):
    # Close to the centre of the gap between T_i=T_j=sqrt(K)
    # and T_i=T_j=sqrt((1+2K)/3). No cut relies on the heuristic.
    c = root((1+5*k)/6)
    for scale in (O,Q(19,20),Q(20,19)):
        a,b = down(c*scale),down(c/scale)
        for den in (16,24,32,48,64):
            r = down((1-k)/den)
            t,v = a+r,b+r
            if not 0<r<min(a,b) or max(t,v)>=1 or (a-r)*(b-r)<=u:
                continue
            if 4*(t*v-k)**2>=(1-t*t)*(1-v*v):
                continue
            if 3*r*r>=1-max(t,v)**2:
                continue
            yield a,b,r
            break


@lru_cache(None)
def blocks(k,u):
    return tuple(boxes(k,u))


def rows(p,D):
    L,U = correlations(D)
    d = code(D)
    m = p.V['N_'+d]
    for i,j in combinations(range(D[1]),2):
        def square(i,a):
            v = f'{d}_{i}_{i}'
            return p.V['time_product_'+v]+p.V['normal_product_'+v]-2*a*p.V[f'T_{d}_{i}']+a*a*m
        for s,(x,y,r) in enumerate(blocks(L[i][j],U[i][j])):
            p.ge(f'angle_gap_{d}_{i}_{j}_{s}',square(i,x)+square(j,y)-r*r*m)


def spread(problem,n,goal):
    # A two-point distribution in every half-length, with independent
    # coordinates. Only a feasible point of the moment relaxation.
    p = witness(problem,n,goal)
    d = 'D'+str(n)
    for i in range(n):
        a = p[f'W_{d}_{i}']
        w = [a-Q(1,25),a+Q(1,25)]
        t = [2*b/(1+b*b) for b in w]
        v = sum(t)/2
        p[f'T_{d}_{i}'] = p[f'Z_{d}_{i}'] = v
        p[f'Y_{d}_{i}'] = sum(u*b for u,b in zip(w,t))/4
        p[f'time_product_{d}_{i}_{i}'] = sum(u*u for u in t)/2
    for i,j in combinations(range(n),2):
        p[f'time_product_{d}_{i}_{j}'] = p[f'T_{d}_{i}']*p[f'T_{d}_{j}']
    return p
