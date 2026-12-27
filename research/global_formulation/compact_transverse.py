"""Products of the distances and a Gram matrix for the transverse vectors."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from math import comb
from . import compact_distances as base,compact_face_model as faces,conic,data
from .compact_distances import Model,Row,code,types,O,Z,root,up,down

def products(p,D,m,e,psd):
    r = D[1]
    d = code(D)
    I = range(r)
    K,U = base.correlations(D)
    G = base.majorant(D)
    # Normalizing the spatial part to have axial coordinate 1
    # gives norm at most M and squared length at most M2.
    a = min(min(row) for row in K)
    M2 = (1 if r==p.n else 2)/(a*a)
    M = up(root(M2,True))
    assert M>=1 and M*M>=M2
    def get(label,i):
        return p.V[f'{label}_{d}_{i}']
    X,T,Y,W,H = ([get(s,i) for i in I] for s in 'XTYWZ')
    def pair(i,j):
        return f'{d}_{min(i,j)}_{max(i,j)}'
    def var(s,i,j):
        return p.var(s+'_'+pair(i,j))
    A = [[var('time_product',i,j) for j in I] for i in I]
    C = [[var('normal_product',i,j) for j in I] for i in I]
    B = [[p.var(f'transverse_{d}_{i}_{j}') if j!=i else Row() for j in I] for i in I]
    z = [p.var(f'centre_transverse_{d}_{i}') for i in I]
    cost = e+sum((p.V['V_'+code(F)+'_'+d] for F in types(p.n) if F[1]+r<=p.n),Row())
    for i in I:
        k = f'{d}_{i}'
        p.ge('transverse_positive_'+k,z[i])
        p.ge('actual_interior_'+k,T[i]-X[i]-z[i])
        p.ge('transverse_norm_'+k,C[i][i]-2*(T[i]-H[i]))
        p.ge('transverse_size_'+k,(M2-1)*m-C[i][i])
        p.ge('transverse_height_'+k,M*(1+M)*(m-H[i])-C[i][i])
        p.ge('centre_plane_'+k,cost-2*(X[i]+z[i])+m+C[i][i])
        p.ge('sech_positive_'+k,4*Y[i]-A[i][i])
        for u in (Q(1,2),Q(3,4),Q(7,8)):
            p.ge(f'sech_plane_{k}_{u.numerator}',4*u*Y[i]+(1-u)**2*m-A[i][i])
        if psd:
            p.psd('sech_identity_'+k,[[m,2*Y[i]],[2*Y[i],4*Y[i]-A[i][i]]])
    for i,j in combinations_with_replacement(I,2):
        tag = pair(i,j)
        p.ge('time_nonnegative_'+tag,A[i][j])
        p.ge('time_complement_'+tag,A[i][j]+m-T[i]-T[j])
        p.ge('time_left_'+tag,T[i]-A[i][j])
        if i==j:
            continue
        p.ge('time_right_'+tag,T[j]-A[i][j])
        diff = p.V['distinct_'+tag]
        tied = m-diff
        for h,k in [(i,j),(j,i)]:
            lab = tag+'_'+str(h)
            p.ge('positive_axis_'+lab,B[h][k])
            p.ge('axial_bound_'+lab,(M-K[h][k])*m-B[h][k])
            p.ge('actual_shadow_'+lab,A[h][k]+M*tied-K[h][k]*m-B[h][k])
            p.ge('equal_height_'+lab,U[h][k]*m+B[h][k]-T[h]+diff)
        p.ge('same_opposite_'+tag,B[i][j]+B[j][i]-2*(1-U[i][j])*tied)
        p.ge('actual_acute_'+tag,A[i][j]+M2*tied-K[i][j]*m-B[i][j]-B[j][i]-C[i][j])
        for k,s in enumerate((-1,1)):
            p.ge('normal_plane_'+tag+'_'+str(k),C[i][i]+C[j][j]+2*s*C[i][j])
    if psd:
        p.psd('time_gram_'+d,[[m]+T]+[[T[i]]+A[i] for i in I])
        block = [[cost]+X+z]
        block += [[X[i]]+[m*G[i][j] for j in I]+[B[j][i] for j in I] for i in I]
        block += [[z[i]]+B[i]+C[i] for i in I]
        p.psd('full_wall_gram_'+d,block)
    if r==p.n and D[0] in 'BD':
        def distinct(j):
            return p.V['distinct_'+pair(0,j)]
        p.ge('end_height_'+d,25*H[0]-23*T[0])
        p.ge('end_defect_'+d,2*distinct(2)-25*(T[0]-H[0]))
        p.ge('end_nested_'+d,distinct(2)-distinct(1))
        p.zero('end_four_'+d,distinct(2)-distinct(3))
        for j in range(4,r):
            p.zero('end_disjoint_'+pair(0,j),distinct(j)-m)
        p.ge('end_time_'+d,T[0]-Q('.485')*m-Q('.125')*distinct(2)-Q('.097')*distinct(1))
        for i,c in enumerate(('.486','.688','.843','.973')):
            p.ge(f'end_five_{d}_{i}',Q(c)*m+(1-Q(c))*distinct(2)-T[i])


def witness(problem,n,goal):
    t = 'D'+str(n)
    p = dict.fromkeys(problem['variables'],Z)
    def put(k,v):
        assert k in p,k
        p[k] = Q(v)
    for k in ('N_'+t,'state_none','num_none_'+t,f'path_none_0_{n}','bin_0_0'):
        put(k,1)
    for k in ('E_'+t,'cost_none_'+t,'slot_0_0_2'):
        put(k,goal)
    put('corner_1',comb(n,2))
    coords = list(map(Q,('.570','.399','.318','.262','.235','.215','.202','.190','.184')))
    assert sum(x*x for x in coords[:n-1])<goal
    vals = ['.52','.648','.71','.74','.76','.776','.785','.79'][:n-2]+['.775']*2
    for i,w in enumerate(map(Q,vals)):
        count = min(i+1,n-1)
        x = down(sum(coords[:count])/root(n if i>=n-2 else count))
        T = 2*w/(1+w*w)
        for s,a in zip('XTZYW',(x,T,T,w*T/2,w),strict=True):
            put(f'{s}_{t}_{i}',a)
    for i,j in combinations_with_replacement(range(n),2):
        if i!=j:
            put(f'distinct_{t}_{i}_{j}',1)
        put(f'time_product_{t}_{i}_{j}',p[f'T_{t}_{i}']*p[f'T_{t}_{j}'])
    return p


def regressions(n):
    # Only the new equations are imposed on these local data.
    # Unit tangent axes on every spherical type, including the
    # dihedral limit, then two exact A2 tests with a transverse part.
    count = 0
    for D in types(n):
        r = D[1]
        d = code(D)
        p = Model(n)
        m = p.var('count')
        e = p.var('energy')
        for F in types(n):
            if F[1]+r<=n:
                p.var('V_'+code(F)+'_'+d)
        for i in range(r):
            for s in 'XTYWZ':
                p.var(f'{s}_{d}_{i}')
        for i,j in combinations(range(r),2):
            p.var(f'distinct_{d}_{i}_{j}')
        products(p,D,m,e,True)
        P = p.export(11)
        v = dict.fromkeys(P['variables'],Z)
        v['count'] = O
        for i in range(r):
            for s in 'TWZ':
                v[f'{s}_{d}_{i}'] = O
            v[f'Y_{d}_{i}'] = Q(1,2)
        for i,j in combinations_with_replacement(range(r),2):
            if i!=j:
                v[f'distinct_{d}_{i}_{j}'] = O
            v[f'time_product_{d}_{i}_{j}'] = O
        conic.check_point(P,v)
        count += 1
        if D!=('A',2):
            continue
        for tied in (True,False):
            # K=1/2. The local coordinates use x=(U1+U2)/10
            # and (in the tied case) an outside component of length 1/10.
            a = Q(3,13)
            if tied:
                # Both V_i=2(U1+U2)/3 + U_out/6 of length 7/6.
                T,Y,W = Q(3,5),Q(1,5),Q(1,3)
                Z0,Z1 = T*6/7,T*6/7
                b,g = Q(1,2),Q(1,2)
                u,w,j = Q(13,36),Q(13,36),-Q(5,36)
                h,l = Q(1,15),Q(1,15)
            else:
                # V1=U1 + a(2U2-U1), V2=U2.
                T,Y,W = Q(24,25),Q(9,25),Q(3,4)
                Z0,Z1 = 13*T/14,T
                b,g = 3*a/2,Z
                u,w,j = 3*a*a,Z,Z
                h,l = 3*a/20,Z
            v['energy'] = Q(3,100)
            v['V_A1_A2'] = Q(int(tied),100)
            v['distinct_A2_0_1'] = Q(int(not tied))
            for i in (0,1):
                for s,y in zip('XTYWZ',(Q(3,20),T,Y,W,(Z0,Z1)[i]),strict=True):
                    v[f'{s}_A2_{i}'] = y
                v[f'centre_transverse_A2_{i}'] = (h,l)[i]
                v[f'transverse_A2_{i}_{1-i}'] = (b,g)[i]
                for k in range(i,2):
                    v[f'time_product_A2_{i}_{k}'] = T*T
                    v[f'normal_product_A2_{i}_{k}'] = j if i!=k else (u,w)[i]
            conic.check_point(P,v)
            count += 1
    return count
