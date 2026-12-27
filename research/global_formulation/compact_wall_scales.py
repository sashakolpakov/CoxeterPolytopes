"""Linear and quadratic height comparisons on the same opposite walls."""
from fractions import Fraction as Q
from .compact_distances import O,Z,code,types
from .compact_angle_gap import spread

HEIGHT = Q(11,20)


def rows(p,D,psd):
    d = code(D)
    m = p.V['N_'+d]
    for i in range(D[1]):
        k = f'{d}_{i}'
        T,X,Y = [p.V[s+'_'+k] for s in 'TXY']
        z = p.V['centre_transverse_'+k]
        a = p.V['time_product_'+k+'_'+str(i)]
        c = p.V['normal_product_'+k+'_'+str(i)]
        f = T-X-z
        # d is the norm of the actual wall after axial normalization.
        v = p.var('wall_scale_'+k)
        p.ge('scale_lower_'+k,v-m+2*Y)
        p.ge('scale_upper_'+k,f*(-1)+HEIGHT*v)
        for j,g in enumerate((Q(1,5),Q(1,4),Q(1,3),Q(2,5),Q(1,2),O)):
            p.ge(f'height_tangent_{k}_{j}',(1+g*g)*m+c-a-2*g*v)
        for j,g in enumerate((Q(1,256),Q(1,16),Q(1,4),O)):
            p.ge(f'tilt_tangent_{k}_{j}',g*g*m+c-2*g*(v-m+2*Y))
        if psd:
            p.psd('scale_gram_'+k,[[m,v],[v,m+c-a]])
            p.psd('tilt_gram_'+k,[[m,v-m+2*Y],[v-m+2*Y,c]])


def point(problem,n,goal=Q('.9')):
    p = spread(problem,n,goal)
    d = 'D'+str(n)
    for i in range(n):
        p[f'wall_scale_{d}_{i}'] = 1-2*p[f'Y_{d}_{i}']
    return p


def modified(problem,n,goal=Q('.9')):
    p = point(problem,n,goal)
    d = 'D'+str(n)
    vals = ['.52','.635','.69','.718','.741','.759','.772','.783'][:n-2]+['.742']*2
    for i,a in enumerate(map(Q,vals)):
        u = Q(1,18) if i==0 else Q(1,25)
        w = [a-u,a+u]
        t = [2*b/(1+b*b) for b in w]
        p[f'W_{d}_{i}'] = a
        p[f'T_{d}_{i}'] = p[f'Z_{d}_{i}'] = sum(t)/2
        p[f'Y_{d}_{i}'] = sum(u*b for u,b in zip(w,t))/4
        p[f'time_product_{d}_{i}_{i}'] = sum(u*u for u in t)/2
        p[f'wall_scale_{d}_{i}'] = 1-2*p[f'Y_{d}_{i}']
    for i in range(n):
        for j in range(i+1,n):
            p[f'time_product_{d}_{i}_{j}'] = p[f'T_{d}_{i}']*p[f'T_{d}_{j}']
    return p


def local_pairs(n):
    """Regress the moment rows independently of the optimization."""
    from itertools import combinations,combinations_with_replacement
    from . import compact_angle_support as planes,conic
    from .compact_distances import Model,correlations
    tests = 0
    for D in types(n):
        d,r = code(D),D[1]
        p = Model(n)
        p.var('N_'+d)
        for i in range(r):
            for h in ('X','Y','T','centre_transverse'):
                p.var(f'{h}_{d}_{i}')
            p.var(f'normal_product_{d}_{i}_{i}')
        for i,j in combinations_with_replacement(range(r),2):
            p.var(f'time_product_{d}_{i}_{j}')
        rows(p,D,True)
        planes.rows(p,D)
        P = p.export(11)
        # Only algebraic rows in this fixture. At the end of the open
        # dihedral band use the limit. Else choose a rational point on
        # the unit circle beyond all finite oblique thresholds.
        _,U = correlations(D)
        a = max((U[i][j] for i,j in combinations(range(r),2)),default=Z)
        T0 = Q(9999,10001) if 3*9999**2>=(1+2*a)*10001**2 else O
        S0 = Q(200,10001) if T0<1 else Z
        for T,H,L in ((T0,S0,S0),(Q(4,5),Q(3,5),O)):
            assert T*T+H*H==1
            # The second choice tests the tilt inequality at positive
            # residual norm. No realizable diagram is asserted.
            c = L*L-H*H
            assert c==0 or 3*c>=H*H
            v = dict.fromkeys(P['variables'],Z)
            v['N_'+d] = O
            for i in range(r):
                tag = f'{d}_{i}'
                v['T_'+tag],v['Y_'+tag],v['X_'+tag] = T,(1-H)/2,T-HEIGHT*L
                v['wall_scale_'+tag] = L
                v[f'normal_product_{tag}_{i}'] = c
                for j in range(i,r):
                    v[f'time_product_{tag}_{j}'] = T*T
            conic.check_point(P,v)
            tests += 1
    # One right, one simple, and one point strictly in the forbidden
    # interval. All numbers are rational, including the correlation.
    for t,u,k,allowed in ((Q(4,5),Q(5,8),Q(1,2),True),
                          (Q(4,5),Q(4,5),Q(23,50),True),
                          (Q(4,5),Q(4,5),Q(1,2),False)):
        A,B,r = planes.comparison(k,k)
        x,y = (t+u)/2,(t-u)/2
        assert ((x-A)*(x-B)+r*y*y>=0)==allowed
        tests += 1
    return tests
