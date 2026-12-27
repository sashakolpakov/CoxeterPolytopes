"""Compact rank and energy marginals using shared opposite-wall distances."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import comb

from . import compact_distance_paths as parent,compact_distances as base
from . import compact_distance_coupling as coupled,conic
from .compact_distances import Z,O,code,types,Row,Model
from .compact_distance_coupling import verify_lower

DESCRIPTION = 'research/global_formulation/compact_distance_marginals.md'
SCALE = 1000
FLOORS = (0,0,90,298,309,448,505,660,700,750,750)


def first(r):
    return Q(FLOORS[r],SCALE)


def pair_cost(n,r,s):
    assert 0<r<=s
    if (r,s) in ((1,4),(2,3),(2,4)):
        return Q(448,SCALE)
    if (r,s)==(1,8) and n==9:
        return Q(3,4)
    return coupled.paircost(('A',r),('A',s))


def bins(n):
    # The two smallest ranks, padded by zeros. Include all ordered
    # values, even the ones subsequently removed by projection cuts.
    for i in range(n//3+1):
        for j in range(i,(n-i)//2+1):
            yield (i,j,n-i-j)


def name(R):
    return '_'.join(map(str,R[:2]))


def ranks(p,m,e):
    n = p.n
    count = [Row() for i in range(n+1)]
    cost = [Row() for i in range(n+1)]
    edges = {}
    spent = {}
    total = Row()
    for R in bins(n):
        tag = name(R)
        q = p.var('bin_'+tag)
        p.ge('bin_mass_'+tag,q)
        total += q
        if R[0]>=3:
            p.ge('three_large_'+tag,-q)
        B = {}
        for i,r in enumerate(R):
            if r:
                y = p.var(f'slot_{tag}_{i}')
                B[i] = y
                count[r] += q
                cost[r] += y
                p.ge(f'rank_price_{tag}_{i}',y-first(r)*q)
        p.ge('slot_budget_'+tag,q-sum(B.values()))
        for i,j in combinations(B,2):
            a,b = R[i],R[j]
            p.ge(f'pair_price_{tag}_{i}_{j}',B[i]+B[j]-pair_cost(n,a,b)*q)
            for k,l in ((i,j),(j,i)):
                u = (R[k],R[l])
                edges[u] = edges.get(u,Row())+q
                spent[u] = spent.get(u,Row())+B[k]
    p.zero('bin_total',total-1)
    for r in range(1,n+1):
        p.zero(f'bin_count_{r}',sum(m[D] for D in types(n) if D[1]==r)-count[r])
        p.zero(f'bin_energy_{r}',sum(e[D] for D in types(n) if D[1]==r)-cost[r])
    for r,s in sorted(edges):
        off = Row()
        pay = Row()
        for D in types(n):
            if D[1]!=r:
                continue
            for E in types(n):
                if E[1]!=s:
                    continue
                a,b = sorted((D,E))
                off += p.V['P_'+code(a)+'_'+code(b)]
                pay += p.V['V_'+code(D)+'_'+code(E)]
        if r<=s:
            p.zero(f'bin_pairs_{r}_{s}',off-edges[r,s])
        p.zero(f'bin_spent_{r}_{s}',pay-spent[r,s])


def build(n,level):
    if level not in (1,2):
        raise ValueError(level)
    p = Model(n)
    m,e,obj = base.populations(p)
    for D in types(n):
        base.distances(p,D,m[D],e[D],level==2)
    M,A,H = coupled.split(p)
    coupled.couple(p,M,A,H,level==2)
    parent.paths(p,M)
    parent.project(p,M,A,H,level==2)
    ranks(p,m,e)
    if n==9:
        p.ge('connected_chain_9',e['A',9]-Q(9,10)*m['A',9])
    problem = p.export(level+6)
    problem['metadata']['actual_polytope_lift'] = DESCRIPTION
    return problem,obj

def prices(n,R):
    tag = name(R)
    nodes = [i for i,r in enumerate(R) if r]
    edges = list(combinations(nodes,2))
    floor = [first(r) for r in R]
    candidates = [(sum(floor),[(f'rank_price_{tag}_{i}',O,None) for i in nodes])]
    for i,j in edges:
        v = sum(floor)-floor[i]-floor[j]+pair_cost(n,R[i],R[j])
        extra = [(f'rank_price_{tag}_{k}',O,None) for k in nodes if k not in (i,j)]
        candidates.append((v,[(f'pair_price_{tag}_{i}_{j}',O,None)]+extra))
    if len(nodes)==3:
        a = sum(pair_cost(n,R[i],R[j]) for i,j in edges)/2
        candidates.append((a,[(f'pair_price_{tag}_{i}_{j}',Q(1,2),None) for i,j in edges]))
    return max(candidates,key=lambda t:t[0])


def lower(problem,n):
    terms,eq,table = [],{},{}
    for r in range(1,n+1):
        eq[f'bin_energy_{r}'] = O
    for R in bins(n):
        s,pieces = prices(n,R)
        terms.extend(pieces)
        table[name(R)] = s
    bound = min(table.values())
    eq['bin_total'] = bound
    terms.extend(('bin_mass_'+k,b-bound,None) for k,b in table.items() if b>bound)
    result = dict(bound=bound,tight=[k for k,b in table.items() if b==bound],
                  prices=table,cone_terms=terms,equality_multipliers=eq)
    verify_lower(problem,n,result)
    return result


def outer_point(problem,n):
    # One complete rank chain with a rational edge moment at each
    # node. This point belongs only to the relaxation.
    p = dict.fromkeys(problem['variables'],Z)
    d = 'B'+str(n)
    def put(k,a):
        assert k in p,k
        p[k] = Q(a)
    energy = first(n)
    for k in ('N_'+d,'state_none','num_none_'+d,f'path_none_0_{n}','bin_0_0'):
        put(k,1)
    for k in ('E_'+d,'cost_none_'+d,'slot_0_0_2'):
        put(k,energy)
    put('corner_1',comb(n,2))
    for i in range(n):
        for x,value in zip('XTZYW',(Q('.65'),Q(4,5),Q(4,5),Q(1,5),Q(1,2)),strict=True):
            put(f'{x}_{d}_{i}',value)
    for i,j in combinations(range(n),2):
        put(f'distinct_{d}_{i}_{j}',Q(3,4))
    return p


def local_checks(problem,n,psd):
    # Verify the projection to all one- and two-slot moments at
    # individual rank atoms and on the complete rational outer point.
    checks = 0
    ranks = set(bins(n))
    assert ranks=={tuple(sorted((a,b,n-a-b))) for a in range(n+1)
                   for b in range(n-a+1)}
    for R in ranks:
        assert tuple(sorted(R))==R and sum(R)==n
        for i,r in enumerate(R):
            if not r:
                continue
            C = [k for j,k in enumerate(R) if k and i!=j]
            assert sum(C)==n-r and len(C)<=2
            for s in range(1,n+1):
                assert C.count(s)==R.count(s)-int(s==r)
                checks += 1
        # Every price in the table is a sum on a singleton, one
        # unordered pair, or half a sum on a triangle.
        assert prices(n,R)[0]>=Q(3,4)
    certificate = lower(problem,n)
    p = outer_point(problem,n)
    verification = conic.check_point(problem,p)
    cost = sum(p['E_'+code(D)] for D in types(n))
    assert cost==certificate['bound']==Q(3,4)
    return dict(lower=certificate,price=cost,point=p,
                point_sha256=verification['candidate_sha256'],ncones=len(verification['blocks']),
                lines=dict(rank_bins=len(ranks),rank_incidence_checks=checks,
                           potentials=problem['metadata']['intrinsic_feature_coordinates']))

def price_receipts(ROOT):
    """Pin every wall calculation and verify the imported source bindings."""
    import ast
    from hashlib import sha256
    import json

    legacy = 'results/compact_wall13_inputs_20261223.json'
    shadow = json.loads((ROOT/legacy).read_text())['sources']
    paths = {legacy}
    def check(j,kinds,cap,short=False):
        path = f'results/compact_wall{j}_20261223.json'
        info = json.loads((ROOT/path).read_text())
        assert info['status']=='PASS_BOUNDED_RESEARCH_CHECK'
        paths.add(path)
        arg = info['command']
        output = info['stdout']
        assert arg[0]=='scripts/check_compact_wall_prices.py'
        assert Q(arg[arg.index('--energy')+1])==Q(cap)
        assert arg[arg.index('--types')+1:arg.index('--types')+1+len(kinds)]==kinds
        if short:
            k = arg.index('--short')
            assert tuple(map(Q,arg[k+1:k+3]))==(0,Q('.52'))
        else:
            assert '--short' not in arg
            if j==13:
                assert '--dimension' not in arg
            else:
                assert arg[arg.index('--dimension')+1]=='10'
        assert int(arg[arg.index('--cover')+1])>=1
        for d in kinds:
            assert f'{d} cap {Q(cap)} covered True' in output
        line = next(x for x in output.splitlines() if x.startswith('bindings '))
        binding = ast.literal_eval(line[len('bindings '):])
        for name,digest in binding.items():
            p = 'scripts/'+name
            if j==13 and p in shadow:
                source = shadow[p].encode()
            else:
                paths.add(p)
                source = (ROOT/p).read_bytes()
            assert sha256(source).hexdigest()==digest,(path,p)

    check(13,['A9'],'.90')
    check(15,['A8','A9'],'.75',True)
    check(16,['A8'],'.70')
    check(17,['A7'],'.66')
    check(18,['A9','A10'],'.75')
    check(19,['B9','D9','B10','D10'],'.75')
    check(20,['D7'],'.66')
    check(21,['B8','D8'],'.70')
    check(22,['B8','D8','E8'],'.75',True)
    for name in ('rankpairs4','two2','four3','atrip1'):
        file = 'results/compact_'+name+'_20261223.json'
        entry = json.loads((ROOT/file).read_text())
        assert entry['status']=='PASS_BOUNDED_RESEARCH_CHECK'
        paths.update([file,entry['command'][0]])
    paths.update(('research/global_formulation/compact_wall_prices.md',
                  'research/global_formulation/compact_projection.md',
                  'scripts/compact_axis_prices.py','scripts/check_compact_anchors.py',
                  'scripts/check_compact_light.py','scripts/check_compact_dihedral_pair.py'))
    return sorted(paths)
