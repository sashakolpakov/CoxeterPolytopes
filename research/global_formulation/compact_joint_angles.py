"""Angle-conditioned moments on a stem, sharing the original edge times."""
from fractions import Fraction as Q
from itertools import product
from . import conic,compact_distance_marginals as ranks
from .compact_distances import Model,Row,O,Z,code,correlations,types
from .compact_label_moments import endpoints

DESCRIPTION = 'research/global_formulation/compact_joint_angles.md'
PAIRS = tuple(product(range(3),repeat=2))
SIGNS = tuple(product(range(2),repeat=2))
PIECES = ('left','right','2','3','4','5','6','tail')


def times(w):
    return (O,2*w/(1+w*w),(1-w*w)/(1+w*w))


def multiply(i,j):
    # Reduced coordinate list 1,t,h,t^2,th, where h^2=1-t^2.
    if min(i,j)==0:
        return ((max(i,j),1),)
    if i==j==2:
        return ((0,1),(3,-1))
    return ((i+j+1,1),)


def entry(M,a,b,c,d):
    return sum((u*v*M[i,j] for i,u in multiply(a,c)
                for j,v in multiply(b,d)),Row())


def spin(a,b):
    # Entries of [[1+h,t],[t,1-h]], no factor 1/2 needed.
    return ((0,1),(2,1-2*a)) if a==b else ((1,1),)


def test(P,tag,A,psd):
    if psd:
        P.psd(tag,A)
    else:
        for i in range(len(A)):
            P.ge(f'{tag}_d{i}',A[i][i])


def split(P,name,state,k,K,psd):
    prefix = f'law_{name}_{state}'
    M = {(a,b):P.var(f'{prefix}_{a}_{b}') for a,b in product(range(5),repeat=2)}
    for (a,b),v in M.items():
        P.ge(f'{prefix}_nonnegative_{a}_{b}',v)
    G = [[entry(M,a,b,c,d) for c,d in PAIRS] for a,b in PAIRS]
    test(P,prefix+'_square',G,psd)
    if state in ('left','right'):
        return M
    def local(l,g,sign,which):
        def cost(i,j):
            return sign*(entry(M,i,j,1,1)-l*M[i,j]-g*entry(M,i,j,2,2))
        F = {(a,b):cost(a,b) for a,b in PAIRS}
        def f(a,b,c,d):
            return sum((x*y*F[i,j] for i,x in spin(a,c)
                        for j,y in spin(b,d)),Row())
        H = [[f(a,b,c,d) for c,d in SIGNS] for a,b in SIGNS]
        test(P,prefix+which,H,psd)
    m = 7 if state=='tail' else int(state)
    a,b = endpoints(m,4)
    local(k,a,1,'_low')
    if state!='tail':
        local(K,b,-1,'_high')
    return M


def measure(P,D,i,j,psd):
    d = code(D)
    tag = f'{d}_{i}_{j}'
    m = P.V['N_'+d]
    L,U = correlations(D)
    pieces = {s:split(P,tag,s,L[i][j],U[i][j],psd) for s in PIECES}
    M = {a:sum((u[a] for u in pieces.values()),Row()) for a in pieces['left']}
    P.zero('joint_mass_'+tag,M[0,0]-m)
    ij = P.V['time_product_'+tag]
    P.zero('joint_times_'+tag,M[1,1]-ij)
    for left in (True,False):
        a,b = (i,j) if left else (j,i)
        h = f'{d}_{a}'
        name = f'{tag}_{a}'
        R = pieces['left' if left else 'right']
        P.ge('joint_tilt_'+name,3*P.V[f'normal_product_{h}_{a}']-R[0,0]+R[3,0] if left
             else 3*P.V[f'normal_product_{h}_{a}']-R[0,0]+R[0,3])
        t = P.V['T_'+h]
        v = (m,t,m-2*P.V['Y_'+h],P.V[f'time_product_{h}_{a}'],
             t-4*P.var('angle_third_'+h))
        for n in range(1,5):
            P.zero(f'joint_axis_{name}_{n}',M[n,0] - v[n] if left else M[0,n] - v[n])
        u,z,w = (P.var(f'neighbour_{h}_{b}_{k}') for k in range(3))
        for n,value in enumerate((2*(u+w)-P.V[f'T_{d}_{b}'],4*w,4*z-ij),2):
            P.zero(f'joint_neighbour_{name}_{n}',
                   M[n,1]-value if left else M[1,n]-value)
    return pieces


def conditions(p,n,psd,rectangle):
    for R in ranks.bins(n):
        if R[0] or R[1]>=3:
            tag = ranks.name(R)
            p.zero('component_exclusion_'+tag,p.V['bin_'+tag])
    p.zero('pure_singleton',p.V['normal_product_A1_0_0'])
    p.zero('pure_singleton_rate',p.V['T_A1_0']-p.V['Z_A1_0'])
    p.zero('pure_singleton_scale',p.V['wall_scale_A1_0']-p.V['N_A1']+2*p.V['Y_A1_0'])
    for d in ('A2','B2','I2'):
        p.zero('one_triangle_'+d,p.V[f'distinct_{d}_0_1'])
    for kind in ('B','D'):
        D = kind,n
        d = code(D)
        m = p.V['N_'+d]
        length = n-(2 if kind=='D' else 0)
        L,U = correlations(D)
        p.ge('end_second_'+d,Q(3,5)*p.V[f'transverse_{d}_0_1']-
             p.V[f'normal_product_{d}_0_0'])
        for i,j,label,values in ((0,2,3,('.7972','.9205','.8','.922','.65')),
                                 (0,1,2,('.809','.887','.839','.91','1'))):
            p.ge(f'time_rectangle_{d}_{i}_{j}',rectangle(p.V,D,i,j,label,*map(Q,values)))
        def cost(i,size):
            s = sum((p.V[f'normal_product_{d}_{j}_{j}'] for j in range(i,i+size)),Row())
            for j in range(i,i+size-1):
                key = f'{d}_{j}_{j+1}'
                s += p.V['time_product_'+key]-L[j][j+1]*m+2*(m-p.V['distinct_'+key])
            return s
        p.ge('five_contacts_'+d,cost(0,5)-m/100)
        for i in range(length-5):
            p.ge(f'six_contacts_{d}_{i}',cost(i,6)-m/(200 if i in (1,2) else 500))
        for i in range(length-2):
            measure(p,D,i,i+2,psd)


def build(parent,n,psd,comparison):
    p = Model(n)
    for k in parent['variables']:
        p.var(k)
    p.measure = {k:list(v) for k,v in parent['metadata']['moment_coordinates'].items()}
    p.B,p.eq = list(parent['blocks']),list(parent['equations'])
    p.labels = list(parent['metadata']['equality_labels'])
    conditions(p,n,psd,comparison)
    P = p.export(14 if psd else 13)
    P['metadata']['actual_polytope_lift'] = DESCRIPTION
    return P


def local(n,psd):
    # Verify every branch as a polynomial evaluation, including the dotted tail.
    cases = 0
    def eval_state(s,t,u,k,K):
        nonlocal cases
        p = Model(n)
        M = split(p,'test',s,k,K,psd)
        x,y = times(t),times(u)
        a,b = [*x,x[1]**2,x[1]*x[2]],[*y,y[1]**2,y[1]*y[2]]
        v = {next(iter(M[i,j])):a[i]*b[j] for i,j in M}
        conic.check_point(p.export(14),v)
        for i,j in PAIRS:
            for c,d in PAIRS:
                assert conic.value(entry(M,i,j,c,d),v)==x[i]*x[c]*y[j]*y[d]
        cases += 1
    for s in PIECES:
        g = Z if s in ('left','right') else endpoints(7 if s=='tail' else int(s),4)[0]
        for w in (Q(3,4),Q(19,20)):
            _,t,h = times(w)
            k = t*t-g*h*h
            assert 0<k<1
            eval_state(s,w,w,k,k)
    eval_state('tail',Q(9,10),Q(9,10),Q(1,2),Q(1,2))
    # Test all moment identifications with asymmetric half-lengths.
    for kind in ('B','D'):
        D = kind,n
        d = code(D)
        for i in range(n-(2 if kind=='D' else 0)-2):
            j = i+2
            for flag in ('left','right','tail'):
                p = Model(n)
                p.var('N_'+d)
                p.var(f'time_product_{d}_{i}_{j}')
                for k in (i,j):
                    for f in ('T','Y'):
                        p.var(f'{f}_{d}_{k}')
                    for f in ('normal','time'):
                        p.var(f'{f}_product_{d}_{k}_{k}')
                allM = measure(p,D,i,j,psd)
                v = dict.fromkeys(p.V,Z)
                v['N_'+d] = O
                w = [Q(9,10),Q(19,20)] if flag=='tail' else [Q(2,5),Q(3,7)]
                a,b = (times(k) for k in w)
                x,y = [*a,a[1]**2,a[1]*a[2]],[*b,b[1]**2,b[1]*b[2]]
                for (r,s),form in allM[flag].items():
                    v[next(iter(form))] = x[r]*y[s]
                v[f'time_product_{d}_{i}_{j}'] = x[1]*y[1]
                for r,k in enumerate((i,j)):
                    _,t,h = times(w[r])
                    A = f'{d}_{k}'
                    v['T_'+A] = t
                    v['Y_'+A] = (1-h)/2
                    v[f'time_product_{A}_{k}'] = t*t
                    v['angle_third_'+A] = w[r]**3/(1+w[r]**2)**2
                    v[f'normal_product_{A}_{k}'] = h*h/3 if flag==('left','right')[r] else Z
                    for m in range(3):
                        v[f'neighbour_{A}_{(j,i)[r]}_{m}'] = times(w[1-r])[1]*w[r]**m/(1+w[r]**2)**2
                conic.check_point(p.export(14),v)
                cases += 1
    return cases
