"""Compact LP and SDP using the same distance in the incident rank-two faces."""
from fractions import Fraction as Q
from itertools import combinations

from . import conic,data,compact_distances as base,compact_distance_coupling as coupled
from . import compact_distance_paths as paths,compact_distance_marginals as parent
from .compact_distances import Model,Row,code,types,O,Z,root,up,down
from .compact_distance_coupling import verify_lower

DESCRIPTION = 'research/global_formulation/compact_face_distances.md'
GOAL = Q(17,20)
SPECIAL = frozenset({(1,4,4),(2,3,4),(2,4,4),(2,2,5)})


def heavy(D):
    d,r = D
    if d=='B':
        return r-2,r-1,4
    if d=='F':
        return 1,2,4
    if d=='H':
        return 0,1,5
    if d=='I':
        return 0,1,0


def weight(m):
    if m==3:
        return Q(1,2),Q(1,2)
    if m==4:
        return down(root(Q(1,2))),up(root(Q(1,2),True))
    assert m in (0,5)
    return down((1+root(5))/4),up((1+root(5,True))/4) if m else O


def gram_rows(p,D,m,e,psd):
    # Each spherical component with a heavy bond has just one.
    # The unknown distances in this block are marginals over copies.
    i,j,l = heavy(D)
    n,t = p.n,code(D)
    b = Q('.505') if n==9 else Q('.595')
    chamber = e+sum((p.V['V_'+code(F)+'_'+t] for F in types(n) if F[1]+D[1]<=n),Row())
    cost = chamber-b*m
    p.ge('face_reserve_'+t,cost)
    g = p.var('contact_'+t)
    h,H = weight(l)
    p.ge('face_contact_lower_'+t,g-h*m)
    p.ge('face_contact_upper_'+t,H*m-g)
    X = [p.V['X_'+t+'_'+str(k)] for k in range(D[1])]
    A = []
    if l:
        L,U = base.inverse(D),base.inverse(D,True)
        diag = [(down(root(L[k][k])),up(root(U[k][k],True))) for k in range(D[1])]
    for k,u in ((i,j),(j,i)):
        tag = t+'_'+str(k)
        a = p.var('face_distance_'+tag)
        A.append(a)
        p.ge('face_positive_'+tag,a)
        p.ge('face_axis_'+tag,X[k]-a)
        if l:
            # a_k = (B diag(sqrt(diag C)) X)_k.
            lo,hi = diag[k][0]*X[k],diag[k][1]*X[k]
            for m0 in data.graph(*D)[k]:
                beta,B = weight(l if m0==u else 3)
                lo -= B*diag[m0][1]*X[m0]
                hi -= beta*diag[m0][0]*X[m0]
            p.ge('face_basis_lower_'+tag,a-lo)
            p.ge('face_basis_upper_'+tag,hi-a)
        else:
            p.ge('face_difference_'+tag,a-X[k]+X[u])
    a,c = A
    # Explicit supporting planes of the same 3 by 3 matrix.
    for k,(u,v) in enumerate(((1,0),(0,1),(1,1),(2,1),(1,2))):
        for h in (1,2):
            p.ge(f'face_plane_{t}_{k}_{h}',
                 cost-2*h*(u*a+v*c)+h*h*((u*u+v*v)*m-2*u*v*g))
    if psd:
        p.psd('face_gram_'+t,[[cost,a,c],[a,m,-g],[c,-g,m]])


def first(n,r):
    if r==n:
        return GOAL
    if r==n-1:
        return Q('.773')
    if r==6:
        return Q('.56')
    return parent.first(r)


def together(n,r,s):
    assert 0<r<=s
    if (r,s)==(1,3):
        return Q('.402')
    if (r,s)==(4,5) or (r in (1,2) and r+s==n):
        return GOAL
    return parent.pair_cost(n,r,s)


def price_rows(p,R):
    tag = parent.name(R)
    indices = [i for i,r in enumerate(R) if r]
    edges = list(combinations(indices,2))
    def single(i):
        return 'rank_price_'+tag+'_'+str(i) if parent.first(R[i])==first(n,R[i]) else 'face_slot_'+tag+'_'+str(i)
    def pair(i,j):
        label = 'pair_price_' if together(n,R[i],R[j])==parent.pair_cost(n,R[i],R[j]) else 'face_pair_'
        return label+tag+f'_{i}_{j}'
    n = sum(R)
    if p is not None:
        m = p.V['bin_'+tag]
        B = {i:p.V[f'slot_{tag}_{i}'] for i in indices}
        for i in indices:
            if single(i).startswith('face_'):
                p.ge(single(i),B[i]-first(n,R[i])*m)
        for i,j in edges:
            if pair(i,j).startswith('face_'):
                p.ge(pair(i,j),B[i]+B[j]-together(n,R[i],R[j])*m)
        if R in SPECIAL:
            p.ge('face_triple_'+tag,sum(B.values())-GOAL*m)
    a = [first(n,r) for r in R]
    choice = [(sum(a),[(single(i),O,None) for i in indices])]
    for i,j in edges:
        add = [(single(k),O,None) for k in indices if k not in (i,j)]
        choice.append((sum(a)-a[i]-a[j]+together(n,R[i],R[j]),[(pair(i,j),O,None)]+add))
    if len(indices)==3:
        v = sum(together(n,R[i],R[j]) for i,j in edges)/2
        choice.append((v,[(pair(i,j),Q(1,2),None) for i,j in edges]))
    if R in SPECIAL:
        choice.append((GOAL,[('face_triple_'+tag,O,None)]))
    return max(choice,key=lambda t:t[0])



def edge_contacts(p,D,m):
    # For a tie, the common unit spatial vector makes known angles
    # to both old axes. For different walls, Jensen's inequality can
    # use the distinct-wall mass before taking scalar expectations.
    t = code(D)
    L,U = base.correlations(D)
    if D[0]!='I':
        C,D0 = base.inverse(D),base.inverse(D,True)
        X = [p.V[f'X_{t}_{i}'] for i in range(D[1])]
        bond = heavy(D)
        for i,J0 in enumerate(data.graph(*D)):
            y = up(root(D0[i][i],True))*X[i]
            for j in J0:
                if bond and {i,j}==set(bond[:2]):
                    h = weight(bond[-1])[0]
                else:
                    h = Q(1,2)
                y -= h*down(root(C[j][j]))*X[j]
            p.ge(f'face_old_normal_{t}_{i}',y)
    def value(s,i,j):
        return p.V[f'{s}_{t}_{i}']+p.V[f'{s}_{t}_{j}']
    for i,j in combinations(range(D[1]),2):
        a = f'{t}_{i}_{j}'
        dist = p.V['distinct_'+a]
        T,W,Z0 = (value(s,i,j) for s in 'TWZ')
        rho = min(O,up(root((1+U[i][j])/2,True)))
        p.ge('face_tie_tilt_'+a,rho*T-Z0+2*(1-rho)*dist)
        r = down(root(L[i][j]))
        for k,q in enumerate((Q(0),Q(1,4),Q(1,2))):
            if r<=2*q/(1+q*q):
                continue
            A,B,C = 2*(1-q*q),4*q**3,(1+q*q)**2
            l = A*base.j(r)+B-C*r
            if l>0:
                p.ge(f'face_tangent_{a}_{k}',A*W+2*B*m-C*T-2*l*dist)

def build(n,level):
    if level not in (1,2):
        raise ValueError(level)
    p = Model(n)
    m,e,obj = base.populations(p)
    for D in types(n):
        base.distances(p,D,m[D],e[D],level==2)
    M,A,H = coupled.split(p)
    coupled.couple(p,M,A,H,level==2)
    paths.paths(p,M)
    paths.project(p,M,A,H,level==2)
    parent.ranks(p,m,e)
    if n==9:
        p.ge('connected_chain_9',e['A',9]-Q(9,10)*m['A',9])
    else:
        p.ge('connected_b_10',e['B',10]-Q(9,10)*m['B',10])
    p.ge('chain_7',e['A',7]-Q('.70')*m['A',7])
    for D in types(n):
        edge_contacts(p,D,m[D])
        if heavy(D):
            gram_rows(p,D,m[D],e[D],level==2)
    for R in parent.bins(n):
        price_rows(p,R)
    problem = p.export(level+8)
    problem['metadata']['actual_polytope_lift'] = DESCRIPTION
    return problem,obj

def lower(problem,n):
    terms,table = [],{}
    for R in parent.bins(n):
        b,pieces = price_rows(None,R)
        terms.extend(pieces)
        table[parent.name(R)] = b
    bound = min(table.values())
    eq = {f'bin_energy_{r}':O for r in range(1,n+1)}
    eq['bin_total'] = bound
    terms.extend(('bin_mass_'+k,b-bound,None) for k,b in table.items() if b>bound)
    result = dict(bound=bound,tight=[k for k,b in table.items() if b==bound],
                  prices=table,cone_terms=terms,equality_multipliers=eq)
    verify_lower(problem,n,result)
    return result


def outer_point(P,n):
    old = parent.outer_point(P,n)
    B,D = 'B'+str(n),'D'+str(n)
    p = dict.fromkeys(P['variables'],Z)
    for k,v in old.items():
        if v:
            key = k.replace(B,D)
            assert key in p
            p[key] = GOAL if key in ('E_'+D,'cost_none_'+D,'slot_0_0_2') else v
    for i in range(n):
        j = i+1
        x = Q('.70')
        k = n-5
        if k<j<=n-2:
            a = Q(j-k,n-1-k)
            target = (1-a)*root(k)+a*root(n)+Q(1,5000)*(j-k)*(n-1-j)
            x = up(x*target/root(j))
        vals = (x,Q('.9'),Q('.75'),Q('.32'),Q('.69'))
        for s,a in zip('XTZYW',vals,strict=True):
            k = f'{s}_{D}_{i}'
            assert k in p
            p[k] = a
    return p


def sample(n,D,h):
    # Isolate the new formulas and test both ends of every contact
    # enclosure. The singular end of the open-ended label pool is included.
    t = code(D)
    i,j,l = heavy(D)
    p = Model(n)
    for F in types(n):
        if F[1]+D[1]<=n:
            p.var('V_'+code(F)+'_'+t)
    for k in range(D[1]):
        p.var(f'X_{t}_{k}')
    gram_rows(p,D,p.var('count'),p.var('energy'),True)
    v = dict.fromkeys(p.V,Z)
    v.update(count=O,energy=GOAL)
    v['contact_'+t] = h
    for k in range(D[1]):
        v[f'X_{t}_{k}'] = Q(1,10)
    if l:
        C = base.inverse(D)
        r = [root(C[k][k]) for k in range(D[1])]
    for k,a in ((i,j),(j,i)):
        x = 1-h
        if l:
            x = r[k]-sum((root(Q(1,2)) if l==4 else (1+root(5))/4)*r[m]
                         if m==a else r[m]/2 for m in data.graph(*D)[k])
        v[f'face_distance_{t}_{k}'] = x/10
    for block in p.B:
        matrix = [[conic.value(y,v) for y in row] for row in block['entries']]
        conic.psd_pivots(matrix)
    return len(p.B)



def interval_checks(n):
    # Real contact identities on pure axes. These test both interval
    # operations independently of existence of a whole chamber.
    from compact_wall import Local,Profile,Range,S,angle,lo,hi,low,up,I
    from compact_contact_strips import Strip
    from compact_vertical_prices import Vertical
    from compact_radial_strips import Radial
    checks = 0
    for kind in ('A','B','D'):
        D = Local(kind+str(n),n,O)
        contact = Strip(D)
        def axis(i):
            return Profile(i,-1,(),(i,),(1<<i,))
        for i,j in combinations(D.old,2):
            a = contact.geom(axis(i),(Z,Z))
            b = contact.geom(axis(j),(Z,Z))
            for g in (I(0),angle(3),angle(4),angle(29),I(Q(9,7))):
                # t_i=t_j forces (1-t^2)=(1-K)/(1+g).
                v = (1-D.K[i][j])/(1+g)
                z = (D.d[i]*v).root()
                w = (D.d[j]*v).root()
                if z.u>1 or w.u>1:
                    continue
                for h in (0,S//11):
                    x,X = max(0,low(z.l)-h),min(S,up(z.u)+h)
                    y,Y = max(0,low(w.l)-h),min(S,up(w.u)+h)
                    out = contact.pair(a,b,x,X,y,Y)
                    assert out and out[1]>=low(z.l) and out[0]<=up(z.u)
                    assert out[3]>=low(w.l) and out[2]<=up(w.u)
                    checks += 1
        D = Vertical(kind+str(n-1),GOAL,7,Z,Q('.28'))
        R = Radial(D,256)
        for i in D.old:
            for beta in (Z,Q(1,2)):
                a = R.geom(axis(i),(beta**2,beta**2))
                for g in (I(0),angle(3),angle(4),angle(33),I(Q(9,5))):
                    if not beta and not g.u:
                        continue
                    for t in (Q(1,10),Q(1,3),Q(49,100)):
                        s = (beta+g*I(1-t*t).root())/t
                        z = (D.d[i]/(s**2+1-beta**2)).root()
                        if z.u>1:
                            continue
                        c = Range(axis(i),max(Z,z.l-Q(1,12)),min(O,z.u+Q(1,12)),(beta**2,beta**2))
                        out = R.anchored((c,))
                        assert out
                        cells,mask = out
                        assert any(mask&(1<<k) and R.grid[k][0]<=t*S<=R.grid[k+1][0]
                                   for k in range(R.count))
                        assert cells[0].z0<=z.u and cells[0].z1>=z.l
                        checks += 1
    assert checks>100
    return checks

def local_checks(problem,n,psd):
    # Both labelled families and the infinite dihedral interval.
    count = heavy_count = 0
    b = Q('.505') if n==9 else Q('.595')
    for D in types(n):
        if not heavy(D):
            continue
        i,j,l = heavy(D)
        assert j in data.graph(*D)[i]
        heavy_count += 1
        lower_h,upper_h = weight(l)
        for h in (lower_h,upper_h):
            assert Q('.707')<=h<=1
            count += sample(n,D,h)
            G = ((O,-h),(-h,O))
            for u,v in ((O,Z),(Z,O),(O,O)):
                a,c = (u-h*v)/4,(v-h*u)/4
                cost = (u*u-2*h*u*v+v*v)/16
                matrix = [[cost,a,c],[a,*G[0]],[c,*G[1]]]
                conic.psd_pivots(matrix)
                assert cost<=1-b
                count += 1
    cert = lower(problem,n)
    point = outer_point(problem,n)
    check = conic.check_point(problem,point)
    value = sum(point['E_'+code(D)] for D in types(n))
    assert value==cert['bound']==GOAL
    return dict(lower=cert,price=value,point=point,
                point_sha256=check['candidate_sha256'],ncones=len(check['blocks']),
                lines=dict(rank_bins=len(cert['prices']),bond_families=heavy_count,
                           quadratic_form_checks=count,contact_checks=interval_checks(n),
                           potentials=problem['metadata']['intrinsic_feature_coordinates']))

def price_receipts(ROOT):
    from hashlib import sha256
    import json,ast
    paths = set(parent.price_receipts(ROOT))
    def record(tag,file):
        path = f'results/compact_{tag}_20261223.json'
        d = json.loads((ROOT/path).read_text())
        assert d['status']=='PASS_BOUNDED_RESEARCH_CHECK'
        args = d['command']
        output = d['stdout']
        assert args[0]==f'scripts/check_compact_{file}.py'
        assert d['checker_sha256']==sha256((ROOT/args[0]).read_bytes()).hexdigest()
        paths.update((args[0],path))
        if tag!='minor3':
            binding = next(s[9:] for s in output.splitlines() if s.startswith('bindings '))
            for name,digest in ast.literal_eval(binding).items():
                key = 'scripts/'+name
                assert sha256((ROOT/key).read_bytes()).hexdigest()==digest,key
                paths.add(key)
        return args,output

    def check(tag,file,types,price,n=None,short=False):
        arg,out = record(tag,file)
        kinds = types.split()
        k = arg.index('--types')+1
        assert arg[k:k+len(kinds)]==kinds
        assert Q(arg[arg.index('--energy')+1])==Q(price)
        if n:
            assert arg[arg.index('--dimension')+1]==str(n)
        if short:
            j = arg.index('--short')
            assert tuple(map(Q,arg[j+1:j+3]))==(0,Q('.52')) and '--v' not in arg
        for name in kinds:
            if file=='low_side':
                assert '--old' not in arg
                assert f'verified all {name} all {Q(price)} intervals' in out
            elif file=='wall_prices' and short:
                assert f'{name} cap ' in out and 'covered True' in out
                assert out.count('covered True')==len(kinds)
            else:
                assert f'{name} cap {Q(price)} covered True' in out
        if file=='height_floor':
            assert '--min-height' not in arg and '--dimension' not in arg

    check('face1','face_budget','B10','.90')
    check('face2','face_budget','D10 A10 B9 D9','.85')
    check('low1','low_side','A7','.85')
    check('low2','low_side','B7 D7 E7 A8 B8 D8 E8','.85')
    check('height1','height_floor','A5 D5','.541')
    for tag,kinds,cost,n in ((25,'A6','.56',10),(26,'A7','.70',10),
                             (27,'A9','.773',10),(28,'B9 D9','.773',10),
                             (29,'A8','.773',9),(30,'B8 D8 E8','.773',9)):
        check('wall'+str(tag),'wall_prices',kinds,cost,n)
    check('wall31','wall_prices','A9','.85',short=True)
    a,b = record('strips1','contact_strips')
    assert a[1:5]==['--types','D9','--energy','.85']
    assert a[a.index('--scope')+1]=='vertical'
    assert '--bands' not in a and '--time-slices' not in a
    assert 'certified vertical D9 17/20 3' in b and b.count('covered True')==3
    for tag,kinds in ((4,'D8'),(5,'B8 E8'),(6,'B9 A8')):
        a,b = record('radial'+str(tag),'radial_strips')
        kinds = kinds.split()
        assert a[1:2+len(kinds)]==['--types',*kinds]
        assert Q(a[a.index('--energy')+1])==GOAL
        assert '--scope' not in a
        for name in kinds:
            assert f'radial certified vertical {name} 0 7/25 17/20 ' in b
    _,output = record('minor3','minor_ranks')
    assert 'rank three and singleton True small triples True' in output
    paths.add('scripts/compact_terminal_side.py')
    return sorted(paths)
