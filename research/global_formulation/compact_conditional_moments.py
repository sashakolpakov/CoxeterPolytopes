"""Keep the same neighbour in a small rational moment problem on each axis.

All sums are over occurrences of one spherical component. Compactness is
unneeded in these algebraic identities. They include the endpoints w=0,1.
"""
from fractions import Fraction as Q
from itertools import product
from .compact_distances import O,Z,code,correlations,types,Row,Model
from .compact_conditional_shadow import t,A,B
from . import conic


def sequence(p,d,i):
    h = f'{d}_{i}'
    T,Y,W = (p.V[f'{s}_{h}'] for s in ('T','Y','W'))
    b = p.V[f'time_product_{h}_{i}']/4
    g = p.var('angle_third_'+h)
    return [p.V['N_'+d]-Y-b,T/2-g,b,g,Y-b,W-T/2-g]


def mixed(p,d,i,j):
    key = f'{d}_{min(i,j)}_{max(i,j)}'
    a,b,c = (p.var(f'neighbour_{d}_{i}_{j}_{k}') for k in range(3))
    return [a,b,c,p.V['time_product_'+key]/2-b,p.V[f'T_{d}_{j}']-a-2*c]


def gram(p,name,y):
    p.psd(name,[[y[i+j] for j in range(3)] for i in range(3)])


def rows(p,D):
    d = code(D)
    L,_ = correlations(D)
    m = p.V['N_'+d]
    for i in range(D[1]):
        h = f'{d}_{i}'
        y = sequence(p,d,i)
        gram(p,'half_forward_'+h,y[1:])
        gram(p,'half_backward_'+h,[y[k]-y[k+1] for k in range(5)])
        for j in range(D[1]):
            if i==j:
                continue
            lab = h+'_'+str(j)
            key = f'{d}_{min(i,j)}_{max(i,j)}'
            tau = m-p.V['distinct_'+key]
            u = mixed(p,d,i,j)
            gram(p,'neighbour_positive_'+lab,u)
            gram(p,'neighbour_below_one_'+lab,[y[k]-u[k] for k in range(5)])
            # sum (1,w)^t(1,w) (T_i T_j-k)/(1+w^2). For a common
            # opposite, add k times the identity to dominate the loss.
            k = L[i][j]
            z = [2*u[r+1]-k*(y[r]+y[r+2]) for r in range(3)]
            p.psd('neighbour_shadow_'+lab,[[z[0]+k*tau,z[1]],[z[1],z[2]+k*tau]])
            # v=T_j, paired with the three rationals w^j/(1+w^2).
            # Their sum for j=0,2 equals one.
            a = p.V[f'time_product_{d}_{j}_{j}']
            c = [u[r]+u[r+2] for r in range(3)]
            p.psd('neighbour_second_'+lab,
                  [[a]+c]+[[c[r]]+[y[r+s] for s in range(3)] for r in range(3)])


def scopes(n,D):
    p = Model(n)
    d,r = code(D),D[1]
    p.var('N_'+d)
    for i in range(r):
        for s in ('T','W','Y'):
            p.var(f'{s}_{d}_{i}')
        for j in range(i,r):
            p.var(f'time_product_{d}_{i}_{j}')
            if i<j:
                p.var(f'distinct_{d}_{i}_{j}')
    rows(p,D)
    return p.export(14)


def atom(P,D,ws,common=False):
    v = dict.fromkeys(P['variables'],Z)
    d,r = code(D),D[1]
    v['N_'+d] = O
    for i,w in enumerate(ws):
        h = f'{d}_{i}'
        v['W_'+h] = w
        v['T_'+h] = t(w)
        v['Y_'+h] = w*t(w)/2
        v['angle_third_'+h] = w**3/(1+w*w)**2
        for j,b in enumerate(ws):
            if j>=i:
                v[f'time_product_{h}_{j}'] = t(w)*t(b)
            if j>i:
                v[f'distinct_{h}_{j}'] = Q(int(not common))
            if j!=i:
                for k in range(3):
                    v[f'neighbour_{h}_{j}_{k}'] = t(b)*w**k/(1+w*w)**2
    return v


def test(n):
    count = 0
    for D in types(n):
        P = scopes(n,D)
        r = D[1]
        for w,tie in ((Z,True),(O,False),(Q(3,4),True)):
            conic.check_point(P,atom(P,D,[w]*r,tie))
            count += 1
        if D==('A',2):
            for w,b in ((Q(1,3),Q(2,3)),(Q(1,2),Q(3,4))):
                conic.check_point(P,atom(P,D,[w,b]))
                count += 1
            fail = atom(P,D,[Q(1,3)]*2)
            for a in P['blocks']:
                if a['name']=='neighbour_shadow_A2_0_1':
                    assert conic.value(a['entries'][0][0],fail)<0
                    break
            else:
                raise AssertionError
    return count
