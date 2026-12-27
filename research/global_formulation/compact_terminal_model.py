"""Joint wall-distance moments and the allocation of a short wall."""
from fractions import Fraction as Q

from . import compact_conditional_moments as neighbour, compact_conditional_shadow as shadow
from . import compact_moved_spin as spin,compact_basis as basis
from . import compact_face_model as parent, compact_transverse as wall
from . import compact_angle_gap as gap, compact_angle_support as angles
from . import compact_wall_scales as scales, conic, compact_distance_marginals as ranks
from .compact_distances import Model, Row, code, types, O, Z
from .compact_distance_coupling import verify_lower

DESCRIPTION = 'research/global_formulation/compact_terminal_distances.md'
GOAL = Q(9,10)
RAISED = {5: Q('.586'), 6: Q('.61')}
NEXT = (Z, Q('.18'), Q('.2679'), Q('.414'), Q('.414'))
SMALL = {(1,4,4),(2,3,4),(2,4,4)}


def register(p,label,tag,b):
    if p is None:
        return
    mass = p.V['bin_'+tag]
    cost = sum((p.V.get('slot_'+tag+'_'+str(k),Row()) for k in range(3)),Row())
    p.ge(label,cost-b*mass)


def price(p,R):
    n = sum(R)
    tag = ranks.name(R)
    prev = parent.price_rows(None,R)
    active = [i for i,r in enumerate(R) if r]
    large = [i for i in active if R[i] in RAISED]
    others = [i for i in active if i not in large]
    if R[0]>=3:
        b,terms = prev
        return O,terms+[('three_large_'+tag,O-b,None)]
    if R in {(0,3,7),(1,1,8),(1,2,7)}:
        label = 'terminal_excluded_'+tag
        register(p,label,tag,O)
        return O,[(label,O,None)]
    if (not R[0] and (R[1]<=2 or R[1:]==(4,5))) or R in SMALL:
        label = 'terminal_joint_'+tag
        register(p,label,tag,GOAL)
        return GOAL,[(label,O,None)]
    if not large:
        return prev
    assert all(R[i] in (1,2,3,4) for i in others)
    small = sum((parent.first(n,R[i]) for i in others),Z)
    if len(others)==2:
        a,b = [R[i] for i in others]
        small = max(small,parent.together(n,a,b))
        if (a,b)==(1,3):
            small = max(small,Q('.44'))
        if (a,b)==(2,2):
            small = max(small,Q('.357'))
    marked = sum((NEXT[R[i]] for i in others),Z)
    if len(large)==1 and R[large[0]]==5:
        marked += (Q('.284')-NEXT[2])*sum(R[i]==2 for i in others)
    weights = {i:RAISED[R[i]]-parent.first(n,R[i]) for i in large}
    c = {i:t+small-marked for i,t in weights.items()}
    d = max([Z,*c.values()])
    cover = 'short_cover_'+tag
    positive = {i:'short_position_'+tag+'_'+str(i) for i in large}
    lower = {i:'long_price_'+tag+'_'+str(i) for i in large}
    side = 'partner_price_'+tag
    if p is not None:
        m = p.V['bin_'+tag]
        B = {i:p.V['slot_'+tag+'_'+str(i)] for i in active}
        h = {i:p.var('short_wall_'+tag+'_'+str(i)) for i in large}
        for i in large:
            p.ge(positive[i],h[i])
            p.ge(lower[i],B[i]-RAISED[R[i]]*m+weights[i]*h[i])
        p.ge(cover,m-sum(h.values()))
        if others:
            p.ge(side,sum(B[i] for i in others)-small*m-(marked-small)*sum(h.values()))
    terms = [(lower[i],O,None) for i in large]
    if others:
        terms.append((side,O,None))
    if d:
        terms.append((cover,d,None))
    terms.extend((positive[i],d-c[i],None) for i in large if d>c[i])
    b = sum(RAISED[R[i]] for i in large)+small-d
    return max(prev,(b,terms),key=lambda q:q[0])


def retained(p,D):
    # The inverse diagonal after deleting i detects contacts that
    # are impossible even at the smallest nonzero Coxeter weight.
    basis.rows(p,D)
    if D[0]=='I':
        return
    d,n = code(D),D[1]
    A,B = basis.inverse(D),basis.inverse(D,True)
    edges = basis.data.graph(*D)
    heavy = parent.heavy(D)
    for i in range(n):
        tag = f'{d}_{i}'
        loss = p.V['wall_scale_'+tag]-p.V['N_'+d]+2*p.V['Y_'+tag]
        def a(k,upper):
            return p.V[f'transverse_{tag}_{k}']*basis.root((B if upper else A)[k][k],upper)
        for j in range(n):
            if j==i:
                continue
            diag = A[j][j]-B[i][j]**2/A[i][i]
            row = -a(j,False)
            for k in edges[j]:
                if k!=i:
                    m = heavy[-1] if heavy and {j,k}==set(heavy[:2]) else 3
                    row += parent.weight(m)[1]*a(k,True)
            if diag>=4:
                p.ge(f'no_contact_{tag}_{j}',row)
            elif diag>0:
                loss += 2*(1-basis.root(1-diag/4,True))*row
        p.ge('contact_loss_'+tag,loss)


# A consequence of the contact spectrum for a whole stretch of the diagram.
STEM_GAP = Q(1,100000)
STEM_PARTS = (
    ('.711','.7564',2,2),('.7564','.7566',1,8),('.7566','.7776',2,3),
    ('.7776','.7788',1,4),('.7788','.784',2,4),('.784','.813',1,3),
    ('.813','.815',3,2),('.815','.89',1,2),
)


def stem_bounds():
    from .compact_label_moments import endpoints
    root = basis.root
    e = STEM_GAP
    u = 1+2*e
    lower,upper = Q(32,45)/u**2,Q(8,9)*u**2
    assert Q('.711')<=lower<=upper<=Q('.89')
    intervals = []
    cursor = Q('.711')
    for l,h,j,m in STEM_PARTS:
        a,b = Q(l),Q(h)
        assert a==cursor and a<b
        cursor = b
        # tau_i^2 at the lower and upper ends. The odd and even
        # times move in opposite directions in the ideal recurrence.
        pairs = [(1/(2*b),u**2/(2*a)),
                 (a,b),(2/(3*b),2*u**2/(3*a)),
                 (9*a/(8*u**2),9*b*u**2/8),
                 (32/(45*b*u**2),32*u**4/(45*a))]
        t,T = pairs[j-1]
        v,V = pairs[j+1]
        assert 0<t<=T<1 and 0<v<=V<1
        k = Q(j,j+2)
        low = (root(t*v)-root(k,True)-e)/root((1-t+e)*(1-v+e),True)
        high = (root(T*V,True)-root(k))/root((1-T)*(1-V))
        A,B = endpoints(m,8)[1],endpoints(m+1,8)[0]
        assert A<low<=high<B,(l,h,j,m,*(float(z) for z in (A,low,high,B)))
        intervals.append([l,h,j,m,low,high])
    assert cursor==Q('.89')
    return intervals


def stem_row(p,D):
    if D[0] not in ('B','D') or D[1]<(5 if D[0]=='B' else 7):
        return
    d = code(D)
    m = p.V['N_'+d]
    K,U = basis.correlations(D)
    price = -STEM_GAP*m
    for i in range(5):
        price += p.V[f'normal_product_{d}_{i}_{i}']
        for j in range(i+1,min(5,i+3)):
            assert K[i][j]**2<=Q(i+1,j+1)<=U[i][j]**2
            tag = f'{d}_{i}_{j}'
            price += 2*(m-p.V['distinct_'+tag])
            if j==i+1:
                price += p.V['time_product_'+tag]-K[i][j]*m
            else:
                price += (p.V['normal_product_'+tag]+p.V['transverse_'+tag]+
                          p.V[f'transverse_{d}_{j}_{i}'])
    p.ge('stem_comparison_'+d,price)


def feasible(problem,n,move=True):
    # Shift the transverse direction to the first retained node.
    # Match each consecutive stem product to its correlation enclosure.
    v = spin.transverse_point(problem,n,GOAL)
    d = 'D'+str(n)
    D = ('D',n)
    L,U = basis.correlations(D)
    def aim(t):
        return Q(t/(1+basis.root(1-t*t))*10**10//1,10**10)
    w = [Z,aim(Q('.887'))]
    for j,k in [(0,1)]+[(m,m-1) for m in range(2,n-2)]:
        t = (L[j][k]+U[j][k])/(2*shadow.t(w[k]))
        if j:
            w.append(aim(t))
        else:
            w[0] = aim(t)
        assert L[j][k]<=shadow.t(w[j])*shadow.t(w[k])<=U[j][k]
    w.extend((Q('.742'),Q('.742')))
    if move:
        w[0] = aim(shadow.t(w[0])+Q(1,40000))
    atom = neighbour.atom(neighbour.scopes(n,D),D,w)
    v.update({key:t for key,t in atom.items() if key in v})
    for j in range(n):
        h = f'{d}_{j}'
        v['Z_'+h] = v['T_'+h]
        v['wall_scale_'+h] = 1-2*v['Y_'+h]
    amount = Q(21,100)
    rho = amount*basis.root(2)
    def norm(j):
        return (basis.root(j)+basis.root(j,True))/2
    for i in (n-2,n-1):
        tag = f'{d}_{i}'
        for j in range(n-2):
            v[f'transverse_{tag}_{j}'] = rho*spin.H(n,1,j+1)/norm(2*(j+1))
        v[f'transverse_{tag}_{2*n-3-i}'] = rho/(n*norm(Q(n,2)))
        v['centre_transverse_'+tag] = amount*(v[f'X_{d}_0']-v['X_'+tag]/basis.root(n))
        v[f'normal_product_{tag}_{i}'] = Q(8,125)
        v['Z_'+tag] = v['T_'+tag]-Q(27,1000)
        v['wall_scale_'+tag] = 1-2*v['Y_'+tag]+Q(17,200)
    v[f'normal_product_{d}_{n-2}_{n-1}'] = amount**2*(spin.H(n,1,1)-Q(2,n*n))
    if move:
        key = d+'_0'
        r = Q(1,70000)
        v['normal_product_'+key+'_0'] = Q(1,25000)
        v['wall_scale_'+key] += Q(3,250000)
        v['Z_'+key] -= Q(1,100000)
        v['centre_transverse_'+key] = r*Q(404,1000)
        for j in range(1,n):
            factor = Q(1,2) if j>=n-2 else O
            size = Q(n,2) if j>=n-2 else 2*(j+1)
            v[f'transverse_{key}_{j}'] = factor*r*basis.root(2)/norm(size)
            if j>=n-2:
                v[f'normal_product_{key}_{j}'] = -r*amount/n
    return v


def old_data(problem,n):
    # Local separation test against both earlier witnesses.
    v = spin.transverse_point(problem,n,GOAL)
    first = scales.modified(problem,n,GOAL)
    out = {}
    for block in problem['blocks']:
        name = block['name']
        if name.startswith((f'projected_D{n}_',f'no_contact_D{n}_')):
            row = block['entries'][0][0]
            data = first if name.startswith('projected_') else v
            out[name] = conic.value(row,data)
    for i in (n-2,n-1):
        assert min(t for k,t in out.items() if k.startswith(f'projected_D{n}_{i}_'))<GOAL-1
        assert out[f'no_contact_D{n}_{i}_3']<-Q(1,25)
    return len(out)


def wall_layer(n,level):
    assert level in (1,2)
    P,obj = parent.build(n,level)
    p = Model(n)
    for key in P['variables']:
        p.var(key)
    p.measure = P['metadata']['moment_coordinates']
    p.B,p.eq,p.labels = P['blocks'],P['equations'],P['metadata']['equality_labels']
    for D in types(n):
        t = code(D)
        wall.products(p,D,p.V['N_'+t],p.V['E_'+t],level==2)
        gap.rows(p,D)
        angles.rows(p,D)
        scales.rows(p,D,level==2)
        spin.energy_rows(p,D,level==2)
        spin.rows(p,D)
        retained(p,D)
        paired_heights(p,D)
        shadow.rows(p,D)
        stem_row(p,D)
        if level==2:
            neighbour.rows(p,D)
    return p,obj


WALL_SLOPES = tuple(map(Q,('.25','.5','1','2')))


def paired_heights(p,D):
    from itertools import combinations
    d,n = code(D),D[1]
    K,_ = basis.correlations(D)
    m = p.V['N_'+d]
    M2 = (1 if n==p.n else 2)/min(map(min,K))**2
    for i,j in combinations(range(n),2):
        tag = f'{d}_{i}_{j}'
        l = p.V[f'wall_scale_{d}_{i}']+p.V[f'wall_scale_{d}_{j}']
        h = Q(11,20)*l
        squared = 2*m
        for a,b in ((i,j),(j,i)):
            s = f'{d}_{a}'
            h += p.V['X_'+s]+p.V['centre_transverse_'+s]-p.V['T_'+s]
            squared += p.V[f'normal_product_{s}_{a}']-p.V[f'time_product_{s}_{a}']
        g = p.V['time_product_'+tag]-p.V['normal_product_'+tag]-K[i][j]*m
        g -= p.V['transverse_'+tag]+p.V[f'transverse_{d}_{j}_{i}']
        tie = m-p.V['distinct_'+tag]
        for x,a in enumerate(WALL_SLOPES):
            p.ge(f'marked_pair_{tag}_{x}',20*a*h+Q(2,3)*g+Q(5,3)*M2*tie-a*l+(a*a*m+squared)/2)


def pair_tests(problem,n,blocks,neutral):
    from itertools import combinations
    # Lower bounds on unmarked energy taken from the two-wall proof.
    L = tuple(map(Q,('0','0','.09','.298','.298','.388','.399','.45','.45')))
    def paid(x,y):
        a = max(Q(1,2),min(Q(11,20),Q(21,20)*y/(x+y)))
        return x*a*a+y*(Q(21,20)-a)**2
    for k in range(1,n):
        for l in range(1,min(k,n-k)+1):
            idle = n-k-l
            x,y = Q(2*k,k+1),Q(2*l,l+1)
            if k<=3 or k==4 and l<=2 or k==5 and l==1:
                assert paid(x,y)+L[idle]>=1,(k,l,idle,paid(x,y))
            elif k>=5:
                assert paid(Q(14,5),y)+L[idle]>=1
                if k<=6:
                    assert paid(Q(5,2) if k==5 else Q(8,3),y)+L[idle]>=1
            elif l==3:
                assert min(paid(2,y),paid(x,2))+L[idle]>=1
            else:
                assert k==l==4 and paid(2,2)>=1 and paid(x,2)>=Q('.984')
    for k,u in ((Q(5,12),'.365'),(Q(8,15),'.359'),(Q(1,2),'.365'),
                (Q(2,5),'.266'),(Q(4,9),'.35'),(Q(3,8),'.267'),(Q(1,3),'.2075')):
        assert k>4*Q(u)**2/(1+Q(u)**2)**2
    for s,c,u in ((Q('.48'),Q(5,6),'.267'),(Q('.478'),Q(3,4),'.2075'),
                  (Q('.95'),Q(1,3),'.177'),(Q('2.66'),Q(3,4),'.266')):
        assert s/(s+1-c)>4*Q(u)/(1+Q(u))**2
    # Evaluate the exported comparisons independently on the weak
    # boundaries of the two branches, including a repeated wall.
    tests = 0
    for D in types(n):
        d = code(D)
        K,_ = basis.correlations(D)
        neutral['N_'+d] = O
        for i,j in combinations(range(D[1]),2):
            tag = f'{d}_{i}_{j}'
            for g,h in ((0,Q(1,20)),(Q(3,2),Z),(-1,Z)):
                # Both scales one, height deficits summing to h.
                neutral['distinct_'+tag] = Q(g>=0)
                neutral['time_product_'+tag] = K[i][j]+g
                for a in (i,j):
                    t = f'{d}_{a}'
                    neutral['wall_scale_'+t] = O
                    neutral[f'time_product_{t}_{a}'] = Z
                    neutral['T_'+t] = Q(11,20)-h/2
                    neutral['X_'+t] = Z
                for u in range(len(WALL_SLOPES)):
                    key = f'marked_pair_{tag}_{u}'
                    assert conic.value(blocks[key][0][0],neutral)>=0,key
                    tests += 1
    return tests


def contact_tests(problem,n):
    # Use exact simply laced stars. Pick one retained contact of
    # weight 1/2 whenever the replacement can be spherical. The
    # old-basis transverse column is K_.j/2 at unit wall scale.
    blocks = {b['name']:b['entries'] for b in problem['blocks']}
    neutral = dict.fromkeys(problem['variables'],Z)
    bounds = stem_bounds()
    previous = feasible(problem,n,False)
    assert conic.value(blocks['stem_comparison_D'+str(n)][0][0],previous)<-STEM_GAP/2
    count = [0,0]
    for D in types(n):
        d,r = code(D),D[1]
        for i in range(r):
            tag = f'{d}_{i}'
            # Exact boundary cases of the normalized height matrix.
            for E,v in ((O,O),(Q(361,400),Q(19,20))):
                m = 'N_'+d
                neutral.update({m:O,'E_'+d:E,'T_'+tag:Q(4,5),
                    'X_'+tag:Q(4,5)-Q(33,100)*v,
                    f'time_product_{tag}_{i}':Q(16,25)})
                for j in range(7):
                    row = blocks[f'normalized_height_{tag}_{j}'][0][0]
                    assert conic.value(row,neutral)>=0
                gram = blocks.get('normalized_height_gram_'+tag)
                if gram:
                    g = [[conic.value(row,neutral) for row in y] for y in gram]
                    conic.psd_pivots(g)
                    assert g[0][0]*g[1][1]==g[0][1]**2
                count[0] += 1
            neutral[m] = neutral['E_'+d] = Z
            if D[0] not in ('A','D','E'):
                continue
            A = basis.inverse(D)
            assert A==basis.inverse(D,True)
            J = [k for k in range(r) if i!=k]
            def K(a,b):
                return A[a][b]-A[a][i]*A[i][b]/A[i][i]
            neutral[m] = neutral['wall_scale_'+tag] = O
            for j in J:
                if K(j,j)>=4:
                    continue
                h = basis.root(1-K(j,j)/4)
                neutral['Y_'+tag] = (1-h)/2
                for k in J:
                    z = (basis.root(A[k][k])+basis.root(A[k][k],True))/2
                    neutral[f'transverse_{tag}_{k}'] = K(k,j)/(2*z)
                names = ['contact_loss_'+tag]+[f'no_contact_{tag}_{k}' for k in J if K(k,k)>=4]
                for name in names:
                    assert conic.value(blocks[name][0][0],neutral)>=0,name
                count[1] += 1
            neutral[m] = Z
    assert min(count)>0
    count.append(pair_tests(problem,n,blocks,dict.fromkeys(problem['variables'],Z)))
    return count+[len(bounds)]


def local_wall_test(n):
    # Just the new local comparisons, separately from all event prices.
    # This is deliberately not a solver input or registration.
    p = wall_layer(n,2)[0]
    P = p.export(12)
    old = old_data(P,n)
    examples = contact_tests(P,n)
    v = feasible(P,n)
    check = conic.check_point(P,v)
    return dict(status='LOCAL_WALL_CHECK_ONLY',dimension=n,old_array_rows=old,
                examples=examples,blocks=len(check['blocks']),point=check['candidate_sha256'])


def build(n,level):
    p,obj = wall_layer(n,level)
    for R in ranks.bins(n):
        price(p,R)
    problem = p.export(level+10)
    problem['metadata']['actual_polytope_lift'] = DESCRIPTION
    return problem,obj


def lower(problem,n):
    terms,table,local = [],{},{}
    blocks = {b['name']:b['entries'] for b in problem['blocks']}
    for R in ranks.bins(n):
        b,pieces = price(None,R)
        terms.extend(pieces)
        tag = ranks.name(R)
        table[tag] = b
        # Independently verify the row for this event on its own.
        # Every coefficient of an auxiliary variable must cancel.
        local[tag] = {}
        summary = Row()
        for name,a,direction in pieces:
            B = blocks[name]
            assert a>=0 and direction is None and len(B)==1
            summary += a*Row(B[0][0])
            local[tag][name] = local[tag].get(name,Z)+a
        expected = Row({'bin_'+tag:-b})
        for i,r in enumerate(R):
            if r:
                expected[f'slot_{tag}_{i}'] = O
        assert summary==expected,(tag,summary,expected)
    bound = min(table.values())
    eq = {f'bin_energy_{r}':O for r in range(1,n+1)}
    eq['bin_total'] = bound
    terms.extend(('bin_mass_'+k,b-bound,None) for k,b in table.items() if b>bound)
    result = dict(bound=bound,tight=[k for k,b in table.items() if b==bound],
                  prices=table,event_rows=local,cone_terms=terms,equality_multipliers=eq)
    verify_lower(problem,n,result)
    return result


def local_checks(problem,n,psd):
    count = wall.regressions(n)
    neighbour_count = neighbour.test(n)
    cert = lower(problem,n)
    c = scales.local_pairs(n)
    separate_tests = contact_tests(problem,n)
    separated = old_data(problem,n)
    v = feasible(problem,n)
    check = conic.check_point(problem,v)
    value = sum(v['E_'+code(D)] for D in types(n))
    assert value==cert['bound']==GOAL
    positions = 0
    for R in ranks.bins(n):
        for i in range(3):
            if R[i] in RAISED:
                assert all(R[j] in (0,1,2,3,4,5,6) for j in range(3))
                positions += 1
    return dict(lower=cert,price=value,point=v,point_sha256=check['candidate_sha256'],
                ncones=len(check['blocks']),
                lines=dict(conditional_edge_checks=neighbour_count,contact_geometries=separate_tests,old_point_rows=separated,all_transverse_tests=count,angle_and_height_tests=c,rank_bins=len(cert['prices']),
                    short_wall_positions=positions,
                    potentials=problem['metadata']['intrinsic_feature_coordinates']))


def price_receipts(ROOT):
    from hashlib import sha256
    import json,ast
    paths = set(parent.price_receipts(ROOT))

    def record(tag,file,kinds='',energy=None):
        path = f'results/compact_{tag}_20261223.json'
        d = json.loads((ROOT/path).read_text())
        assert d['status']=='PASS_BOUNDED_RESEARCH_CHECK'
        args = d['command']
        output = d['stdout']
        assert args[0]==f'scripts/check_compact_{file}.py'
        assert d['checker_sha256']==sha256((ROOT/args[0]).read_bytes()).hexdigest()
        paths.update((args[0],path))
        binding = next(s[9:] for s in output.splitlines() if s.startswith('bindings '))
        for name,digest in ast.literal_eval(binding).items():
            key = name if '/' in name else 'scripts/'+name
            assert sha256((ROOT/key).read_bytes()).hexdigest()==digest,key
            paths.add(key)
        if kinds:
            j = args.index('--types')+1
            assert args[j:j+len(kinds.split())]==kinds.split()
        if energy is not None:
            assert Q(args[args.index('--energy')+1])==Q(energy)
        return args,output

    for tag,file in (('crosswall1','transverse'),('gapwall1','angle_gap'),
                     ('scalewall2','wall_scales')):
        a,b = record(tag,file)
        for n in (9,10):
            if file=='wall_scales':
                assert f'scale and angle tests {n} ' in b
            for level in (1,2):
                assert f'trial {n} {level} ' in b
    _,b = record('spin1','moved_spin')
    for n in (9,10):
        assert f'comparison arrays {n} violations 0 []' in b
        assert f'moved checks {n} ' in b
    _,b = record('shortpartners1','short_partners')
    assert 'small cases passed' in b
    _,b = record('threesingle1','three_single')
    assert 'rank three and singleton 11/25' in b
    for tag,kinds,cap in ((1,'A5 D5','.56'),(3,'A6 D6','.61'),(5,'A5 D5 B5','.586'),
                          (6,'A7 D7 B7 E7','.705'),(7,'A8 D8 B8 E8','.735')):
        a,b = record('shortwall'+str(tag),'short_wall',kinds,cap)
        assert '--height' not in a and '--dimension' not in a and '--short' not in a
        if tag==1:
            assert '--test-short' in a
        for name in kinds.split():
            assert f'floor covered {name} 10 1/5 {Q(cap)}' in b
    four = 'A4 B4 D4 F4 H4'
    for tag,x,y,e in ((2,'.448','.486',GOAL),(8,'.448','.552',O),(9,'.552','.586',O)):
        a,b = record('shortwall'+str(tag),'short_wall',four,e)
        assert a[a.index('--short')+1]=='5'
        assert Q(a[a.index('--min-side')+1])==Q(x) and Q(a[a.index('--max-side')+1])==Q(y)
        for name in four.split():
            assert f'short anchor covered {name} 5 {Q(x)} {Q(y)} {e}' in b
    a,b = record('adjacent1','anchor_side','A5 D5 B5',GOAL)
    assert '--threshold' not in a
    for name in ('A5','D5','B5'):
        assert f'side covered {name} 4 207/500 56/125 9/10 ' in b
    a,b = record('puretie3','pure_ties','A4 D4','.452')
    for name in ('A4','D4'):
        assert f'no pure tie excluded {name} 10 113/250' in b
    _,b = record('rankfour3','rank_four')
    assert 'dihedral high low, singleton and mixed True True True True' in b
    a,b = record('nested4','nested_faces','A10 D10 B9 D9',GOAL)
    assert '--dimension' not in a and '--part' not in a and '--prefix' not in a
    for name in ('A10','D10'):
        assert f'face result {name} {name[1:]} 9/10 whole None None None 0 True' in b
    def connected(tag,name,l,h):
        method = 'triple_support' if tag.startswith('triple') else 'moved_endpoints'
        args,output = record(tag,method,name,GOAL)
        assert not set(('--part','--prefix','--deep-floor','--large')).intersection(args)
        if '--window' in args:
            k = args.index('--window')+1
            assert tuple(map(Q,args[k:k+2]))==(l,h)
        else:
            assert l==0 and h==1
        if method=='triple_support':
            assert f'support result {name} 9 9/10 {l} {h} True' in output
        else:
            assert f'endpoints covered {name} 9/10 None 1' in output
    connected('triple1','B9',Z,O)
    start = Z
    for tag,bound in (('triple2','.34'),('ep5','.50'),('ep6','.62'),('ep7','.76'),('ep8','1')):
        end = Q(bound)
        assert start<end<=1
        connected(tag,'D9',start,end)
        start = end
    assert start==1
    a,b = record('point1','shared_point','B8',GOAL)
    assert '--window' not in a and Q(a[a.index('--large')+1])==Q('.773')
    assert 'tail covered B8 1 all 9/10 773/1000 5' in b
    for name,tags in (('D8',(2,3,4)),('E8',(5,)),('B9',(6,)),('D9',(7,))):
        cursor = 0
        bands = tuple(map(Q,('0','.195','.245','.277','.313','.357')))
        for tag in tags:
            a,b = record('segment'+str(tag),'paired_segment',name,GOAL)
            assert '--slices' not in a and Q(a[a.index('--large')+1])==Q('.773')
            j = a.index('--bands')+1
            assert tuple(map(Q,a[j:a.index('--range')]))==bands
            j = a.index('--range')+1
            l,h = map(int,a[j:j+2])
            assert cursor==l<h<=len(bands)-1
            assert f'paired covered {name} 9/10 773/1000 {l} {h}' in b
            for i in range(l,h):
                expected = [str(bands[i]),str(bands[i+1]),0]
                assert f'paired pass {name} {i} {expected} ' in b
            cursor = h
        assert cursor==len(bands)-1
    for tag,kinds,r,minimum in ((1,'D7 A7 B7 E7',2,'.70'),(3,'A8 D8 B8 E8',2,'.70'),
                               (4,'A8 A9',1,'.773')):
        prefix,file = ('livecost','side_energy') if tag==1 else ('tailcost','tail_costs')
        a,b = record(prefix+str(tag),file,kinds,GOAL)
        assert '--old' not in a and '--prefix' not in a
        assert int(a[a.index('--side')+1])==r and Q(a[a.index('--large')+1])==Q(minimum)
        for name in kinds.split():
            assert f'tail covered {name} {r} all 9/10 {Q(minimum)} ' in b
    return sorted(paths)
