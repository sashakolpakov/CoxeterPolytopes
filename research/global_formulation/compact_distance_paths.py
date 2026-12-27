"""Rank paths and a reciprocal comparison at a short isolated direction."""
from fractions import Fraction as Q
from functools import lru_cache
from . import compact_distance_coupling as parent
from . import compact_distances as base
from . import conic
from .compact_distances import code,types,floor,root,down,O,Z,Row,Model
from .compact_distance_coupling import label,states,SINGLE,verify_lower

DESCRIPTION = 'research/global_formulation/compact_distance_paths.md'
RAD = root(3,True)


def paths(p,M):
    for S in states(p.n):
        a = label(S)
        R = p.n-(S[1] if S else 0)
        mu = p.V['state_'+a]
        residual = [Row() for _ in range(R+1)]
        residual[0] -= mu
        residual[R] += mu
        for r in range(1,R+1):
            total = sum(M[S,D] for D in types(p.n) if D[1]==r)
            for j in range(R-r+1):
                k = f'{a}_{j}_{r}'
                y = p.var('path_'+k)
                p.ge('arc_'+k,y)
                residual[j] += y
                residual[j+r] -= y
                total -= y
            p.zero(f'used_{a}_{r}',total)
        for j in range(R+1):
            p.zero(f'flow_{a}_{j}',residual[j])


@lru_cache(None)
def plane(D):
    # The parameters choose good supporting planes. Every rational choice
    # in range gives a valid inequality, including at the endpoints.
    W,C = parent.weights(D)
    b = parent.remaining(D)
    a = down(root(b/C))
    q = down(root(b*C))
    t = min(Q(1,2),(1-q*q)/(2*RAD*q))
    z = down(t/(1+root(1-t*t,True)))
    l = 2*(1-z*z)/(1+z*z)**2
    c = 4*z**3/(1+z*z)**2
    k = 2*q*q*RAD/(1+q*q)
    assert 0<q<=1 and 0<z<Q(28,100) and a>0
    return (W,C,a,q,z,l,c,k*l,2*q/(1+q*q)-k*c)


def project(p,M,A,H,psd):
    total = Row()
    for D in types(p.n):
        if (SINGLE,D) not in M:
            continue
        d,r = code(D),D[1]
        m,e,v = M[SINGLE,D],A[SINGLE,D],H[SINGLE,D]
        x = p.var('isolated_'+d)
        total += r*x
        p.ge('isolated_min_'+d,x-p.V['short_half_'+d])
        p.ge('isolated_max_'+d,Q(7,25)*m-x)
        if psd:
            p.psd('isolated_square_'+d,[[v,x],[x,m]])
        if D==SINGLE:
            continue
        W,C,a,q,z,l,c,s,b = plane(D)
        X = [p.V[f'conditional_X_{d}_{i}'] for i in range(r)]
        p.ge('isolated_plane_'+d,v-2*z*x+z*z*m)
        p.ge('weighted_axes_'+d,e-2*a*sum(w*y for w,y in zip(W,X,strict=True))+a*a*C*m)
        for i,y in enumerate(X):
            p.ge(f'reciprocal_plane_{d}_{i}',y+s*x-b*m)
            if psd:
                p.psd(f'reciprocal_{d}_{i}',[[y,m],[m,y+2*RAD*(l*x+c*m)]])
    x = p.var('isolated_total')
    p.zero('isolated_sum',total-(p.n-1)*x)
    p.ge('isolated_present',p.V['X_A1_0']-x)
    p.ge('isolated_rest',p.V['N_A1']-p.V['state_A1']-p.V['X_A1_0']+x)


def build(n,level):
    if level not in (1,2):
        raise ValueError(level)
    p = Model(n)
    m,e,obj = base.populations(p)
    for D in types(n):
        base.distances(p,D,m[D],e[D],level==2)
    M,A,H = parent.split(p)
    parent.couple(p,M,A,H,level==2)
    paths(p,M)
    project(p,M,A,H,level==2)
    problem = p.export(level+4)
    problem['metadata']['actual_polytope_lift'] = DESCRIPTION
    return problem,obj


def price(n,S,D,psd):
    known = parent.price(n,S,D,psd)
    if S!=SINGLE or D==SINGLE:
        return known
    d,r = code(D),D[1]
    W,C,a,q,z,l,c,s,b = plane(D)
    rho = Q(r,n-1)
    xi = rho*z/(a*s)
    if xi>1:
        return known
    value = (1-xi)*parent.remaining(D)+xi*(2*a*b-a*a*C)-rho*z*z
    if value<=known[0]:
        return known
    terms = [('ordinary_floor_A1_'+d,1-xi,None),
             ('isolated_plane_'+d,rho,None),('weighted_axes_'+d,xi,None)]
    terms.extend((f'reciprocal_plane_{d}_{i}',2*a*xi*w,None) for i,w in enumerate(W) if w)
    return value,terms

def lower(problem,n,psd,unit=price):
    terms,eq,table,winners = [],{},{},{}
    for D in types(n):
        eq['whole_energy_'+code(D)] = O
    for S in states(n):
        a = label(S)
        R = n-(S[1] if S else 0)
        if S:
            eq['marked_totals_'+a] = Q(-1,R)
        best = {}
        for r in range(1,R+1):
            costs = {}
            for D in types(n):
                if D[1]!=r:
                    continue
                costs[D],pieces = unit(n,S,D,psd)
                terms.extend(pieces)
            best[r] = min(costs.values())
            eq[f'used_{a}_{r}'] = best[r]
            for D,cost in costs.items():
                terms.append(('count_'+a+'_'+code(D),cost-best[r],None))
        V = [Z]
        segment = []
        for j in range(1,R+1):
            u,r = min((V[j-k]+best[k],k) for k in range(1,j+1))
            V.append(u)
            segment.append(r)
            eq[f'flow_{a}_{j}'] = -u
            for k in range(1,j+1):
                terms.append((f'arc_{a}_{j-k}_{k}',best[k]+V[j-k]-u,None))
        table[a] = V
        j = R
        winners[a] = []
        while j:
            k = segment[j-1]
            winners[a].append(k)
            j -= k
    bound,tight = min((V[-1],a) for a,V in table.items())
    eq['mass'] = bound
    for a,V in table.items():
        terms.append(('state_nonnegative_'+a,V[-1]-bound,None))
    result = dict(bound=bound,tight=[tight,winners[tight]],prices=table,minimizing_ranks=winners,
                  cone_terms=[t for t in terms if t[1]],equality_multipliers=eq)
    verify_lower(problem,n,result)
    return result


def outer_point(problem,n):
    p = parent.outer_point(problem,n)
    d = f'A{n-1}'
    p[f'path_A1_0_{n-1}'] = O
    x = Q(13,25)
    u = Q(9,40)
    for k in ('isolated_'+d,'isolated_total','X_A1_0'):
        p[k] = u
    for k in ('short_energy_A1','marked_cost_A1_'+d,'E_A1','V_A1_'+d):
        p[k] = u*u
    for i in range(n-1):
        for prefix in ('','conditional_'):
            p[prefix+f'X_{d}_{i}'] = x
    return p


def local_checks(problem,n,psd):
    # The derivative estimate is uniform on [0,13/25].
    tmax = Q(13,25)
    assert 4*parent.ALPHA/(1+parent.ALPHA)**2<tmax*tmax
    assert 1-tmax*tmax>Q(854,1000)**2
    assert 1+3*tmax*tmax<Q(1346,1000)**2
    assert 9*tmax*tmax<Q(116,100)**2*(1+3*tmax*tmax)
    assert Q(26,100)*Q(1346,1000)/Q(854,1000)**3+Q(116,100)<root(3)
    assert RAD**2>=3
    arcs = 0
    for S in states(n):
        R = n-(S[1] if S else 0)
        for j in range(R):
            for k in range(1,R-j+1):
                name = f'path_{label(S)}_{j}_{k}'
                assert name in problem['variables']
                arcs += 1
    checks = 0
    for D in types(n):
        if not 2<=D[1]<=n-1:
            continue
        W,C,a,q,z,l,c,s,b = plane(D)
        assert min(W)>=0 and sum(W)==1
        for j in range(29):
            v = Q(j,100)
            t = 2*v/(1+v*v)
            x = root(1+3*t*t,True)-root(3)*t
            assert t<=l*v+c and x+s*v>=b and x*(x+2*RAD*(l*v+c))>=1
            checks += 1
    certificate = lower(problem,n,psd)
    p = outer_point(problem,n)
    verified = conic.check_point(problem,p)
    cost = sum(p['E_'+code(D)] for D in types(n))
    assert Z<certificate['bound']<=cost<1
    return dict(lower=certificate,price=cost,point=p,point_sha256=verified['candidate_sha256'],
                ncones=len(verified['blocks']),lines=dict(arcs=arcs,reciprocal_checks=checks))
