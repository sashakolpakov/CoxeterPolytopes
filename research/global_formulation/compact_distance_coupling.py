"""Condition the compact distance model on its one possible short component."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from . import compact_distances as base
from .compact_distances import code,floor,types,down,root,correlations,majorant,Row,Model,O,Z
from . import conic

DESCRIPTION = 'research/global_formulation/compact_distance_coupling.md'
SINGLE = ('A',1)
ALPHA = Q(77,1000)


def label(D):
    return 'none' if D is None else code(D)


def states(n):
    return (None,)+tuple(D for D in types(n) if D[1]<=2)


def remaining(D):
    return max(floor(D),ALPHA*D[1]) if D[1]<=2 else floor(D)


def paircost(S,D):
    return down(2-root(3,True)) if S==D==SINGLE else down(root(3)-root(2,True))


def split(p):
    n = p.n
    M,A,C,B,H = {},{},{},{},{}
    for S in states(n):
        r = S[1] if S else 0
        a = label(S)
        C[S] = rho = p.var('state_'+a)
        p.ge('state_nonnegative_'+a,rho)
        if S:
            B[S] = b = p.var('short_energy_'+a)
            p.ge('short_floor_'+a,b-floor(S)*rho)
            p.ge('short_upper_'+a,r*ALPHA*rho-b)
        partners = [D for D in types(n) if r+D[1]<=n]
        for D in partners:
            k = a+'_'+code(D)
            M[S,D] = m = p.var('num_'+k)
            A[S,D] = e = p.var('cost_'+k)
            p.ge('count_'+k,m)
            p.ge('ordinary_floor_'+k,e-remaining(D)*m)
            p.ge('other_cap_'+k,m-e)
            if S:
                H[S,D] = v = p.var('marked_cost_'+k)
                p.ge('marked_floor_'+k,v-floor(S)*m)
                p.ge('marked_cap_'+k,r*ALPHA*m-v)
                p.ge('marked_pair_'+k,v+e-paircost(S,D)*m)
                P = p.V['P_'+'_'.join(map(code,sorted((D,S))))]
                p.ge('parent_count_'+k,P-(2 if S==D else 1)*m)
                if S==D:
                    p.ge('parent_energy_'+k,p.V['V_'+k]-e-v)
                else:
                    p.ge('parent_marked_cost_'+k,p.V['V_'+k]-v)
                    p.ge('parent_cost_'+k,p.V['V_'+code(D)+'_'+a]-e)
        p.zero('rank_'+a,sum(D[1]*M[S,D] for D in partners)-(n-r)*rho)
        p.ge('count_cap_'+a,(4-int(bool(S)))*rho-sum(M[S,D] for D in partners))
        p.ge('budget_'+a,rho-B.get(S,Row())-sum(A[S,D] for D in partners))
        if S:
            p.zero('marked_totals_'+a,sum(D[1]*H[S,D] for D in partners)-(n-r)*B[S])
    p.zero('mass',sum(C.values())-1)
    for D in types(n):
        p.zero('whole_count_'+code(D),p.V['N_'+code(D)]-C.get(D,Row())-
               sum(M[S,D] for S in states(n) if (S,D) in M))
        p.zero('whole_energy_'+code(D),p.V['E_'+code(D)]-B.get(D,Row())-
               sum(A[S,D] for S in states(n) if (S,D) in A))
    return M,A,H


def line_ok(a,b):
    """Certify u+a*v >= b when 8*u*v >= (1-u^2)(1-v^2)."""
    from math import comb
    w = b/a
    power = [1-b*b,2*b*b-8*b*w,-b*b+8*b*w-(1-b*b)*w*w,-2*b*b*w*w,b*b*w*w]
    B = [sum(power[j]*Q(comb(i,j),comb(4,j)) for j in range(i+1)) for i in range(5)]
    def good(B,depth):
        if min(B)>=0:
            return True
        if not depth or min(B[0],B[-1])<0:
            return False
        left,right = [B[0]],[B[-1]]
        while len(B)>1:
            B = [(x+y)/2 for x,y in zip(B,B[1:])]
            left.append(B[0])
            right.insert(0,B[-1])
        return good(left,depth-1) and good(right,depth-1)
    return good(B,12)


@lru_cache(None)
def lines():
    result = []
    for a in (Q(4),Q(7,2),Q(3),Q(5,2),Q(2),Q(7,4),Q(3,2),Q(5,4),O):
        l,h = 0,100001
        while h>l+1:
            m = (l+h)//2
            if line_ok(a,Q(m,100000)):
                l = m
            else:
                h = m
        b = Q(l,100000)
        assert line_ok(a,b)
        result.append((a,b))
    return tuple(result)


def couple(p,M,A,H,semidefinite):
    n = p.n
    Usum = Row()
    for D in types(n):
        if (SINGLE,D) not in M:
            continue
        d,r = code(D),D[1]
        m,e,v = M[SINGLE,D],A[SINGLE,D],H[SINGLE,D]
        u = p.var('short_half_'+d)
        Usum += r*u
        p.ge('low_half_'+d,u)
        p.ge('high_half_'+d,Q(7,25)*m-u)
        for j in range(1,6):
            q = Q(j,20)
            p.ge(f'short_plane_{d}_{j}',v-2*q*u+q*q*m)
        if semidefinite:
            p.psd('short_square_'+d,[[v,u],[u,m]])
        if D==SINGLE:
            continue
        rest = p.V['N_'+d]-m
        X = []
        for i in range(r):
            name = f'{d}_{i}'
            x,w,z = [p.var('conditional_'+k+'_'+name) for k in ('X','W','Z')]
            X.append(x)
            for k,y in zip(('X','W','Z'),(x,w,z),strict=True):
                rem = p.V[k+'_'+name]-y
                p.ge('rest_value_'+k+'_'+name,rem)
                p.ge('rest_cap_'+k+'_'+name,rest-rem)
            p.ge('conditional_distance_'+name,x-w)
            p.ge('conditional_axis_'+name,m-x)
            p.ge('conditional_wall_'+name,m-z)
            p.ge('conditional_height_'+name,z+2*u-m)
            for j,(a,b) in enumerate(lines()):
                p.ge(f'short_curve_{name}_{j}',w+a*u-b*m)
        K = majorant(D)
        if semidefinite:
            p.psd('conditional_gram_'+d,[[e]+X]+
                  [[X[i]]+[m*K[i][k] for k in range(r)] for i in range(r)])
        # Energies of the same conditional vectors in the scalar relaxation.
        for j in (1,2,3):
            q = Q(j,4)
            for i in range(r):
                p.ge(f'conditional_plane_{d}_{j}_{i}',e-2*q*X[i]+q*q*m)
        i,k = min(combinations(range(r),2),key=lambda pair:K[pair[0]][pair[1]])
        B = (K[i][i]+K[k][k]+2*K[i][k])/4
        p.ge('conditional_endpoints_'+d,e-X[i]-X[k]+B*m)
    h = p.var('short_half_total')
    p.zero('short_reuse',Usum-(n-1)*h)
    p.ge('short_nonnegative',h)
    p.ge('short_present',p.V['W_A1_0']-h)
    p.ge('remaining_singletons',p.V['N_A1']-p.V['state_A1']-p.V['W_A1_0']+h)
    if semidefinite:
        p.psd('short_one',[[p.V['short_energy_A1'],h],[h,p.V['state_A1']]])


def build(n,level):
    if level not in (1,2):
        raise ValueError(level)
    p = Model(n)
    m,e,obj = base.populations(p)
    for D in types(n):
        base.distances(p,D,m[D],e[D],level>=2)
    couple(p,*split(p),level>=2)
    problem = p.export(level+2)
    problem['metadata']['actual_polytope_lift'] = DESCRIPTION
    return problem,obj


@lru_cache(None)
def weights(D):
    """Nonnegative weights of sum one, using only rational operations."""
    K = majorant(D)
    J = list(range(D[1]))
    while J:
        A = [[K[i][j] for j in J]+[O] for i in J]
        for i in range(len(J)):
            a = A[i][i]
            assert a>0
            A[i] = [v/a for v in A[i]]
            for j in range(len(J)):
                if j!=i:
                    A[j] = [x-A[j][i]*y for x,y in zip(A[j],A[i],strict=True)]
        i = min(range(len(J)),key=lambda k:A[k][-1])
        if A[i][-1]<0:
            J.pop(i)
            continue
        W = [Z]*D[1]
        for i,k in enumerate(J):
            W[k] = max(0,down(A[i][-1]))
        s = sum(W)
        assert s>0
        W = tuple(w/s for w in W)
        return W,sum(W[i]*W[j]*K[i][j] for i in J for j in J)
    raise ValueError('empty support')


def price(n,S,D,psd):
    """Find a linear lower certificate for cost + r/(n-s)*marked_cost."""
    k = label(S)+'_'+code(D)
    b = remaining(D)
    if not S:
        return b,[('ordinary_floor_'+k,O,None)]
    rho = Q(D[1],n-S[1])
    trials = [
        (b+rho*floor(S),[('ordinary_floor_'+k,O,None),('marked_floor_'+k,rho,None)]),
        (paircost(S,D)-(1-rho)*S[1]*ALPHA,
         [('marked_pair_'+k,O,None),('marked_cap_'+k,1-rho,None)])]
    if S==SINGLE and D!=SINGLE:
        d,r = code(D),D[1]
        K = majorant(D)
        i,kend = min(combinations(range(r),2),key=lambda e:K[e[0]][e[1]])
        for j,(l,c) in enumerate(lines()):
            if psd:
                W,B = weights(D)
                a = down(root(b/B))
                z = (c-a*B)/l
                if z<=0:
                    continue
                if rho*z>a*l:
                    a = rho*c/(rho*B+l*l)
                    z = a*l/rho
                choices = [(a,z,'conditional_gram_'+d,[O]+[-a*q for q in W],
                            'short_square_'+d,[O,-z])]
            else:
                W = tuple(Q(int(q in (i,kend)),2) for q in range(r))
                B = (K[i][i]+K[kend][kend]+2*K[i][kend])/4
                choices = [(O,Q(num,20),'conditional_endpoints_'+d,None,
                            f'short_plane_{d}_{num}',None) for num in range(1,6)]
            for a,z,t1,v1,t2,v2 in choices:
                xi = rho*z/(a*l)
                if xi>1:
                    continue
                value = (1-xi)*b+xi*(2*a*c-a*a*B)-rho*z*z
                parts = [('ordinary_floor_'+k,1-xi,None),(t1,xi,v1),(t2,rho,v2)]
                for node,w in enumerate(W):
                    if w:
                        coeff = 2*xi*a*w
                        parts.append((f'conditional_distance_{d}_{node}',coeff,None))
                        parts.append((f'short_curve_{d}_{node}_{j}',coeff,None))
                trials.append((value,parts))
    return max(trials,key=lambda v:v[0])


def lower_certificate(problem,n,psd):
    cones = {b['name']:b['entries'] for b in problem['blocks']}
    eq = dict(zip(problem['metadata']['equality_labels'],problem['equations'],strict=True))
    assert len(cones)==len(problem['blocks']) and len(eq)==len(problem['equations'])
    best = {}
    for S in states(n):
        r = S[1] if S else 0
        for D in types(n):
            if D[1]+r<=n:
                b,parts = price(n,S,D,psd)
                best[S,D] = b*Q(n-r,D[1]),b,parts
    tight = min(best,key=lambda key:best[key][0])
    bound = down(best[tight][0])
    terms,prices = [],{}
    for (S,D),(_,b,parts) in best.items():
        terms.extend(parts)
        r = S[1] if S else 0
        k = label(S)+'_'+code(D)
        terms.append(('count_'+k,b-bound*Q(D[1],n-r),None))
        prices[k] = b
    multipliers = {}
    for S in states(n):
        r = S[1] if S else 0
        k = label(S)
        if S:
            multipliers['marked_totals_'+k] = Q(-1,n-r)
        multipliers['rank_'+k] = bound/(n-r)
    for D in types(n):
        multipliers['whole_energy_'+code(D)] = O
    multipliers['mass'] = bound
    result = dict(bound=bound,tight=[label(D) for D in tight],row_prices=prices,
                  cone_terms=terms,equality_multipliers=multipliers)
    verify_lower(problem,n,result)
    return result


def verify_lower(problem,n,certificate):
    """Replay original-array matrix quadratic forms, without optimization."""
    cones = {b['name']:b['entries'] for b in problem['blocks']}
    eq = dict(zip(problem['metadata']['equality_labels'],problem['equations'],strict=True))
    value = Row()
    for name,scale,w in certificate['cone_terms']:
        assert Q(scale)>=0
        M = cones[name]
        v = [O] if w is None else list(map(Q,w))
        assert len(M)==len(v)
        for i,a in enumerate(v):
            for j,b in enumerate(v):
                value += Row(M[i][j])*(Q(scale)*a*b)
    for name,weight in certificate['equality_multipliers'].items():
        value += Row(eq[name])*Q(weight)
    expected = sum((Row({'E_'+code(D):O}) for D in types(n)),Row())-Q(certificate['bound'])
    if value!=expected:
        raise AssertionError(list((value-expected).items())[:5])


def outer_point(problem,n):
    """A nonzero, coupled relaxation point. Not a Coxeter realization."""
    point = base.lifted_point(problem,n,True)
    D = ('A',n-1)
    d = code(D)
    k = 'A1_'+d
    s = Q(1,5)
    point['state_A1'] = point['num_'+k] = O
    point['cost_'+k] = floor(D)
    point['short_energy_A1'] = point['marked_cost_'+k] = s*s
    point['E_A1'] = point['V_'+k] = s*s
    point['X_A1_0'] = s
    point['short_half_'+d] = point['short_half_total'] = s
    for i in range(n-1):
        for name,value in (('X',Q(1,2)),('T',Q(4,5)),('Z',Q(13,20)),
                            ('Y',Q(1,5)),('W',Q(1,2))):
            tag = f'{name}_{d}_{i}'
            point[tag] = value
            if name in ('X','W','Z'):
                point['conditional_'+tag] = value
    assert set(point)==set(problem['variables'])
    return point


def local_checks(problem,n,psd):
    lower = lower_certificate(problem,n,psd)
    upper = outer_point(problem,n)
    verification = conic.check_point(problem,upper)
    cost = sum(upper['E_'+code(D)] for D in types(n))
    assert floor(('A',n-1))<lower['bound']<=cost<1
    assert lower['bound']>Z
    for a,b in lines():
        assert a>=1 and 0<b<=1 and line_ok(a,b)
    return dict(lower=lower,price=cost,point=upper,
                point_sha256=verification['candidate_sha256'],
                ncones=len(verification['blocks']),lines=lines())
