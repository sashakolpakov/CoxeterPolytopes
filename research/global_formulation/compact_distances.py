"""Compact endpoint LP and distance SDP. See compact_distances.md for the lift."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from functools import lru_cache
from math import isqrt, comb
from . import conic, data

Z,O,HALF = Q(0),Q(1),Q(1,2)
DESCRIPTION = 'research/global_formulation/compact_distances.md'
SCALE = 10**7
FLOORS = {
    'A': (0,0,90,313,309,448,505,560,613,659,700),
    'B': (0,0,90,298,492,579,633,678,700,700,700),
    'D': (0,0,0,0,414,517,577,628,670,700,700),
    'E': (0,0,0,0,0,0,618,700,700),
    'F': (0,0,0,0,492),
    'H': (0,0,0,298,309),
    'I': (0,0,90)
}


def root(x,upper=False):
    if x<0:
        raise ValueError(x)
    y = isqrt(Q(x)*10**24//1)
    return Q(y+int(upper and y*y!=x*10**24),10**12)


def down(x):
    return Q(x*SCALE//1,SCALE)


def up(x):
    return -down(-x)


def j(t):
    return down(t/(1+root(1-t*t,True)))


def floor(D):
    return Q(FLOORS[D[0]][D[1]],1000)


def code(D):
    return D[0]+str(D[1])


def types(n):
    if n not in (9,10):
        raise ValueError('Use one of the separately validated compact endpoints')
    return tuple(d for d in data.finite_types() if d[1]<=n)


def inverse(D,upper=False):
    name,r = D
    A = data.graph(*D)
    M = [[Q(i==k) for k in range(r)]*2 for i in range(r)]
    for i in range(r):
        for k in A[i]:
            if name=='H' and max(i,k)==1:
                b = (1+root(5,upper))/4
            elif name=='B' and max(i,k)==r-1 or name=='F' and max(i,k)==2:
                b = root(HALF,upper)
            else:
                b = HALF
            M[i][k] = -b
    for i in range(r):
        a = M[i][i]
        assert a>0
        M[i] = [v/a for v in M[i]]
        for k in range(r):
            if i!=k:
                M[k] = [v-M[k][i]*w for v,w in zip(M[k],M[i],strict=True)]
    return [row[r:] for row in M]


@lru_cache(None)
def correlations(D):
    if D==('I',2):
        a = down((1+root(5))/4)
        return ((O,a),(a,O)), ((O,O),(O,O))
    r = D[1]
    A,B = inverse(D),inverse(D,True)
    L = tuple(tuple(O if i==k else down(A[i][k]/root(B[i][i]*B[k][k],True))
                    for k in range(r)) for i in range(r))
    U = tuple(tuple(O if i==k else min(O,up(B[i][k]/root(A[i][i]*A[k][k])))
                    for k in range(r)) for i in range(r))
    assert all(0<L[i][k]<=U[i][k]<=1 for i,k in product(range(r),repeat=2))
    return L,U


def majorant(D):
    # For every K in the enclosure the difference is diagonally dominant.
    L,U = correlations(D)
    r = D[1]
    return [[O+sum((U[i][a]-L[i][a])/2 for a in range(r)) if i==k
             else (U[i][k]+L[i][k])/2 for k in range(r)] for i in range(r)]


class Row(dict):
    def __add__(self,other):
        return Row(conic.plus(self,other if isinstance(other,dict) else conic.form(other)))
    __radd__ = __add__

    def __neg__(self):
        return Row(conic.times(-1,self))

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,c):
        return Row(conic.times(c,self))
    __rmul__ = __mul__

    def __truediv__(self,c):
        return self*(O/c)


class Model:
    def __init__(self,n):
        self.n = n
        self.V,self.eq,self.B,self.labels = {},[],[],[]
        self.measure = {}

    def var(self,tag,measure='marked_vertex'):
        if tag not in self.V:
            self.V[tag] = Row({tag:O})
            self.measure.setdefault(measure,[]).append(((tag,),tag))
        return self.V[tag]

    def zero(self,label,form):
        self.eq.append(form)
        self.labels.append(label)

    def ge(self,label,form):
        self.psd(label,[[form]])

    def psd(self,label,M):
        self.B.append(dict(name=label,entries=M))

    def export(self,level):
        return conic.model(tuple(self.V),self.B,self.eq,dict(
            threshold=self.n,upper_dimension=self.n,parity='odd' if self.n%2 else 'even',
            scope='compact fixed dimension, one farthest vertex and every incident two-face',
            uniform_strengthening_level=level,actual_polytope_lift=DESCRIPTION,
            selected_vertex_or_face_diagram_lists_used=False,
            all_measures_are_necessary_moments_not_realizability_assertions=True,
            spherical_and_affine_rank_parameters_unbounded=True,
            rank_scope='Full family ranks subject only to total rank n. Compactness forbids every affine factor. Dihedral labels are unbounded.',
            intrinsic_feature_coordinates=26,independent_source_review_complete=False,
            moment_coordinates=self.measure,measure_mass_scales={a:1 for a in self.measure},
            global_bound_changed=False,equality_labels=self.labels))


@lru_cache(None)
def source():
    return data.literal_module()


@lru_cache(None)
def cross(D,E):
    return sum((source().finite_cross_weight(D,i,E,k)
                for i,k in product(range(D[1]),range(E[1]))),Z)


def populations(p):
    n = p.n
    Dset = types(n)
    mass,energy,pairs,spent = {},{},{},{}
    for D in Dset:
        t = code(D)
        mass[D] = m = p.var('N_'+t)
        energy[D] = e = p.var('E_'+t)
        p.ge('count_'+t,m)
        p.ge('component_floor_'+t,e-floor(D)*m)
        p.ge('component_cap_'+t,m-e)
    p.zero('rank',sum(D[1]*mass[D] for D in Dset)-n)
    p.ge('at_most_four',4-sum(mass.values()))
    margin = 1-sum(energy.values())
    p.ge('farthest_energy_budget',margin)
    for D,F in combinations_with_replacement(Dset,2):
        if D[1]+F[1]>n:
            continue
        a,b = code(D),code(F)
        pairs[D,F] = pairs[F,D] = m = p.var(f'P_{a}_{b}')
        p.ge(f'joint_{a}_{b}',m)
        for X,Y in ((D,F),(F,D)) if D!=F else ((D,F),):
            k = code(X)+'_'+code(Y)
            spent[X,Y] = e = p.var('V_'+k)
            p.ge('conditional_floor_'+k,e-floor(X)*m)
        q = spent[D,F]+spent[F,D]
        price = down(2-root(3,True)) if max(D[1],F[1])==1 else down(root(3)-root(2,True))
        p.ge(f'pair_floor_{a}_{b}',q-price*m)
        p.ge(f'pair_budget_{a}_{b}',m-q)
    for D in Dset:
        t = code(D)
        partners = [F for F in Dset if (D,F) in pairs]
        if not partners:
            continue
        p.zero('conditional_rank_'+t,
               sum(F[1]*pairs[D,F] for F in partners)-(n-D[1])*mass[D])
        p.zero('conditional_energy_'+t,
               sum(F[1]*spent[D,F] for F in partners)-(n-D[1])*energy[D])
        p.ge('all_other_energies_'+t,
             mass[D]-energy[D]-sum(spent[F,D] for F in partners))
        p.ge('all_other_counts_'+t,3*mass[D]-sum(pairs[D,F] for F in partners))
    # At most one rank-one or rank-two component can fall short
    # of .077 per node. Its shortfall is at most .077.
    small = [D for D in Dset if D[1]<=2]
    full = sum(mass[D] for D in Dset if D[1]==n)
    alpha = Q(77,1000)
    p.ge('small_rank_budget',sum(energy[D] for D in small)-
         alpha*(sum(D[1]*mass[D] for D in small)-1+full))
    alpha = floor(('A',n-1))/(n-1)
    p.ge('small_rank_at_support',sum(energy[D] for D in small)-
         alpha*(sum(D[1]*mass[D] for D in small)-1+full))
    # One vertex, all incident polygonal corners. Count a pair of different
    # components once, including when their types agree.
    assert min(data.feature_minimum_ranks().values())>n
    phi = [Row() for _ in range(26)]
    phi[0] = Row(conic.form(comb(n,2)))
    phi[1] = sum(comb(D[1],2)*mass[D] for D in Dset)
    phi[3] = sum((cross(D,F)*m/2 for (D,F),m in pairs.items()),Row())
    atoms = data.atoms()
    C = [p.var('corner_'+str(i),'incident_corners') for i in range(26)]
    for k in range(26):
        p.ge(f'corner_mass_{k}',C[k])
        p.zero(f'feature_marginal_phi{k}_potential0',
               phi[k]-sum(atoms[a][k]*C[a] for a in range(26)))
    return mass,energy,margin


def distances(p,D,m,e,semidefinite):
    d,r = code(D),D[1]
    L,U = correlations(D)
    # Wall distances use the *complete* normal. The foreign norm is
    # below one, and the native norm exceeds one.
    kmin = min(map(min,L))
    native = O if r==p.n else HALF
    factor = down(kmin*root(native))
    angular = down(root(kmin*native))
    nodes = range(r)
    used = {}
    x,t,z = [],[],[]
    for i in nodes:
        a = f'{d}_{i}'
        X,T,Zi,Y,W = [p.var(tag+'_'+a) for tag in ('X','T','Z','Y','W')]
        x.append(X)
        t.append(T)
        z.append(Zi)
        p.ge('nonnegative_'+a,Y)
        p.ge('upper_half_angle_'+a,T/2-Y)
        p.ge('lower_half_edge_'+a,W-T/2)
        p.ge('farthest_'+a,X-W)
        p.ge('interior_'+a,T-X)
        p.ge('finite_edge_'+a,m-T)
        p.ge('perpendicular_'+a,T-Zi)
        p.ge('native_projection_'+a,Zi-factor*T)
        for num in (1,2,3):
            q = Q(num,4)
            p.ge(f'energy_{a}_{num}',e-2*q*X+q*q*m)
            p.ge(f'edge_{a}_{num}',2*(1-q*q)*W+4*q**3*m-(1+q*q)**2*T)
        if semidefinite:
            p.psd('moment_u_'+a,[[T/2,Y],[Y,W-T/2]])
            p.psd('moment_1_u_'+a,[[m-Y-T/2,T/2-Y],[T/2-Y,Y-W+T/2]])
    if semidefinite:
        K = majorant(D)
        p.psd('direction_gram_'+d,[[e]+x]+
              [[x[i]]+[m*K[i][k] for k in nodes] for i in nodes])
    same = [Row() for _ in nodes]
    tied_bonds = Row()
    graph = data.graph(*D)
    for i,k in combinations(nodes,2):
        a = f'{d}_{i}_{k}'
        delta = p.var('distinct_'+a)
        used[i,k] = delta
        same[i] += m-delta
        same[k] += m-delta
        b = L[i][k]
        aroot = down(root(b))
        p.ge('long_polygon_'+a,delta)
        p.ge('triangle_'+a,m-delta)
        p.ge('length_sum_'+a,t[i]+t[k]-2*aroot*delta)
        p.ge('height_sum_'+a,z[i]+z[k]-2*angular*delta)
        p.ge('same_wall_left_'+a,delta-z[i]+z[k])
        p.ge('same_wall_right_'+a,delta-z[k]+z[i])
        p.ge('angle_energy_'+a,e-j(b)*delta)
        p.ge('two_axes_'+a,x[i]+x[k]-down((1+b)*root(j(b)))*delta)
        p.ge('angle_left_'+a,x[i]-b*x[k])
        p.ge('angle_right_'+a,x[k]-b*x[i])
        p.ge('two_axis_support_'+a,e-x[i]-x[k]+(1+U[i][k])*m/2)
        if i in graph[k]:
            tied_bonds += m-delta
        if semidefinite:
            p.psd('edge_product_'+a,[[t[i],aroot*delta],[aroot*delta,t[k]]])
            p.psd('wall_product_'+a,[[z[i],angular*delta],[angular*delta,z[k]]])
    if r>=5:
        for i in nodes:
            p.ge(f'closure_limit_{d}_{i}',3*m-same[i])
        p.ge('blocks_'+d,(r-(r+3)//4)*m-tied_bonds)
        p.ge('all_pairs_'+d,(6*(r//4)+comb(r%4,2))*m-sum(same)/2)
    return dict(projection=x,edge=t,wall=z,distinct=used)


def build(n,level):
    if level not in (0,1,2):
        raise ValueError(level)
    p = Model(n)
    m,e,obj = populations(p)
    if level:
        for D in types(n):
            distances(p,D,m[D],e[D],level>=2)
    return p.export(level),obj


def lifted_point(problem,n,short=False):
    """Rational outer point. Its fractional corners need no realization."""
    a,b = ('A',n-1),('A',1)
    h,l = code(a),code(b)
    point = dict.fromkeys(problem['variables'],Z)
    def put(name,value):
        if name in point:
            point[name] = Q(value)
    for D in (a,b):
        t = code(D)
        put('N_'+t,1)
        put('E_'+t,floor(a) if D==a else Q(1,16) if short else 0)
        u,x,z = ((Q(3,7),HALF,Q(3,5)) if D==a else
                 (Q(1,5),Q(1,4),Q(9,25)) if short else (Z,Z,Z))
        for i in range(D[1]):
            for key,y in zip(('X','T','Z','Y','W'),
                             (x,2*u/(1+u*u),z,u*u/(1+u*u),u),strict=True):
                put(f'{key}_{t}_{i}',y)
        for i,k in combinations(range(D[1]),2):
            put(f'distinct_{t}_{i}_{k}',Q(3,4))
    put(f'P_{l}_{h}',1)
    put(f'V_{l}_{h}',point['E_'+l])
    put(f'V_{h}_{l}',point['E_'+h])
    put('corner_1',comb(n-1,2))
    put('corner_3',cross(a,b))
    put('corner_0',n-1-cross(a,b))
    return point


def local_checks(problem,n):
    checked = 0
    for D in types(n):
        r = D[1]
        assert all(source().finite_same_weight(D,i,k)==1
                   for i,k in combinations(range(r),2))
        K = majorant(D)
        conic.psd_pivots(K)
        for F in types(n):
            if r+F[1]<=n:
                assert 0<=cross(D,F)==cross(F,D)<=r*F[1]
                checked += 1
    # Exact local distance lift, including zero and infinity.
    count = 0
    for k in range(33):
        u = Q(k,32)
        T,Y = 2*u/(1+u*u),u*u/(1+u*u)
        assert T*T+(1-2*Y)**2==1 and 0<=u<=T<=1
        for b in (0,1):
            w = u if b else 1-u
            M = [[w/(1+u*u),w*u/(1+u*u)],[w*u/(1+u*u),w*u*u/(1+u*u)]]
            computed = ([[T/2,Y],[Y,u-T/2]] if b else
                        [[1-Y-T/2,T/2-Y],[T/2-Y,Y-u+T/2]])
            assert M==computed
            conic.psd_pivots(M)
            count += 1
    points = []
    for flag in (False,True):
        result = conic.check_point(problem,lifted_point(problem,n,flag))
        points.append(result['candidate_sha256'])
    return dict(complete_types=len(types(n)),ordered_pair_table_checks=checked,
                endpoint_moment_identities=count,verified_outer_points=points,
                geometry_of_outer_points_asserted=False)


def price_replay(problem,n):
    """Nonnegative scalar multipliers giving the exact bound b_(n-1)."""
    b = floor(('A',n-1))
    alpha = b/(n-1)
    assert alpha<=Q(77,1000)
    # Use the member of the small-component family at this slope.
    index = {block['name']:block['entries'][0][0] for block in problem['blocks']}
    cost = Row()
    used = {}
    def add(tag,value):
        nonlocal cost
        assert value>=0
        used[tag] = value
        cost += Row(index[tag])*value
    add('small_rank_at_support',O)
    for D in types(n):
        if D[1]>=3:
            add('component_floor_'+code(D),O)
            value = floor(D)-alpha*(D[1]-int(D[1]==n))
            add('count_'+code(D),value)
    rank = problem['equations'][problem['metadata']['equality_labels'].index('rank')]
    cost += Row(rank)*alpha
    expect = sum((Row({'E_'+code(D):O}) for D in types(n)),Row())-b
    assert cost==expect
    point = lifted_point(problem,n)
    audit = conic.check_point(problem,point)
    assert conic.value(expect,point)==0
    return dict(exact_minimum_energy=b,rank_equality_multiplier=alpha,
                cone_weights=used,attaining_point=point,point_sha256=audit['candidate_sha256'],
                all_source_cones_checked=len(audit['blocks']))
