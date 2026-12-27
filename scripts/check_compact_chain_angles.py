"""Test all native and pair angles at a single pure connected A event.

Rational checks against the original models. Only the search for test
points has a finite pattern list. No use of infeasibility of this list.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from math import isqrt
from functools import lru_cache
import sys,os,json,argparse,gc
ROOT = Path(__file__).resolve().parents[1]
S = 10**14


def sq(x):
    return Q(isqrt(x*S*S//1),S)


def rnd(x):
    return Q(x*S//1,S)


@lru_cache(None)
def cosine(label):
    from research.global_formulation.compact_label_moments import endpoints
    a,b = endpoints(label,6)
    return rnd((a+b)/2)


@lru_cache(None)
def k(n,i,j):
    return sq(Q(i*(n+1-j),j*(n+1-i)))


def step(t,c,g):
    a = g*sq(1-t*t)
    z = t*t+a*a
    return rnd((c*t+a*sq(z-c*c))/z)


@lru_cache(None)
def start(n,m):
    a,b = Q(86,100),Q(95,100)
    for _ in range(47):
        r = (a+b)/2
        x = rnd(k(n,1,2)/r)
        y = step(r,k(n,2,3),cosine(3))
        if x*y-k(n,1,3)>cosine(m)*sq(1-x*x)*sq(1-y*y):
            a = r
        else:
            b = r
    return (x,rnd(r),y)


def model(n,m,p,q):
    x,y,z = start(n,m)
    t = step(z,k(n,3,4),cosine(p))
    u = step(t,k(n,4,5),cosine(q))
    targets = [x,y,z,t,u]
    w = [rnd(v/(1+sq(1-v*v))) for v in targets]
    contacts = {(1,2):2,(2,3):3,(1,3):m,(3,4):p,(4,5):q}
    contacts.update({(n+1-j,n+1-i):l for (i,j),l in list(contacts.items())})
    return w+w[:n-5][::-1],contacts


def constraints(n,W,contact):
    from research.global_formulation.compact_distances import correlations
    from research.global_formulation.compact_label_moments import endpoints
    L,U = correlations(('A',n))
    def t(i):
        w = W[i-1]
        return 2*w/(1+w*w)
    def h(i):
        w = W[i-1]
        return (1-w*w)/(1+w*w)
    N = n+1
    native = [1-Q(2*i*(N-i),N)*h(i)**2 for i in range(1,N)]
    if min(native)<=0:
        return 'native'
    costs = []
    for i,j in combinations(range(1,N),2):
        a,b = t(i)*t(j)-U[i-1][j-1],t(i)*t(j)-L[i-1][j-1]
        c = h(i)*h(j)
        if (i,j) in contact:
            lo,hi = endpoints(contact[i,j],6)
            if not a<lo*c<=hi*c<b:
                return f'finite{i},{j}'
        else:
            if a<=c:
                return f'other{i},{j}'
        if i+1==j:
            costs.append(b)
    norm = [0]+[sq(Q(i*(N-i),N)) for i in range(1,6)]
    def target(price):
        mark = min(Q(43,80),Q(11,20)*sq(price))
        return [0]+[norm[i]*max(W[i-1],t(i)-mark*h(i)) for i in range(1,6)]
    a,b = 899,1000
    while b>a+1:
        u = (a+b)//2
        if axis_points(target(Q(u,1000)),norm,n)[0]+Q(1,10000)<=Q(u,1000):
            b = u
        else:
            a = u
    price = Q(b,1000)
    energy,x = axis_points(target(price),norm,n)
    return price,x,min(sum(costs[i:i+3]) for i in range(len(costs)-2)),min(native)


def axis_points(partial,norm,n):
    # Least concave nondecreasing majorant on the first half.
    points = [0]
    for i in range(1,6):
        while len(points)>1:
            j,l = points[-2:]
            if (partial[l]-partial[j])*(i-l)>(partial[i]-partial[l])*(l-j):
                break
            points.pop()
        if partial[i]>partial[points[-1]]:
            points.append(i)
    coords = []
    for j,i in zip(points,points[1:]):
        coords += [(partial[i]-partial[j])/(i-j)]*(i-j)
    coords += [0]*(5-len(coords))
    energy = 2*sum(x*x for x in coords)
    axes = [rnd(sum(coords[:i])/norm[i])+Q(1,100000) for i in range(1,6)]
    x = axes+axes[:n-5][::-1]
    return energy,x


def nearby(n,W,pattern):
    """Exact angle realization on the listed normals, local only."""
    from research.global_formulation.compact_label_moments import endpoints
    from research.global_formulation.compact_distances import root
    N = n+1
    def ratio(i,j):
        c = Q(i*(N-j),j*(N-i))
        return root(c),root(c,True)
    def next_axis(x,i,m):
        # Positive solution of x*y-K=g*sqrt(1-x*x)*sqrt(1-y*y).
        c,C = ratio(i,i+1)
        g,G = endpoints(m,6)
        assert C<x<1
        u,v = g*root(1-x*x),G*root(1-x*x,True)
        l,h = x*x+u*u,x*x+v*v
        assert l>C*C
        return ((c*x+u*root(l-C*C))/h,(C*x+v*root(h-c*c,True))/l)
    def pair(l,h,i,m):
        a,b = next_axis(h,i,m)[0],next_axis(l,i,m)[1]
        assert 0<a<=b<1
        return a,b
    def contact(v,w,i,j):
        c,C = ratio(i,j)
        x,X = v
        y,Y = w
        assert x*y>C
        return ((x*y-C)/root((1-x*x)*(1-y*y),True),
                (X*Y-c)/root((1-X*X)*(1-Y*Y)))
    m,p,q = pattern
    t = [2*w/(1+w*w) for w in W]
    r,s = t[1]-Q(1,10**9),t[1]+Q(1,10**9)
    def cross(x):
        return contact(pair(x,x,1,2),pair(x,x,2,3),1,3)
    l,h = endpoints(m,6)
    assert cross(r)[0]>h and cross(s)[1]<l
    bounds = [pair(r,s,1,2),(r,s),pair(r,s,2,3)]
    bounds.append(pair(*bounds[-1],3,p))
    bounds.append(pair(*bounds[-1],4,q))
    bounds += bounds[:n-5][::-1]
    for i,(x,X) in enumerate(bounds,1):
        assert t[i-1]-Q(1,10**6)<x<X<t[i-1]+Q(1,10**6)
        assert Q(2*i*(N-i),N)*(1-x*x)<1
    C = model(n,*pattern)[1]
    for i,j in combinations(range(1,N),2):
        if (i,j) not in C:
            assert contact(bounds[i-1],bounds[j-1],i,j)[0]>1
    print('nearby pair angles',n,pattern,'all checked',flush=True)


def price_certificate(n,W,radius,faces=False):
    """If all times stay in their bands and all residuals are small,
    price the centre by elementary two-wall comparisons."""
    from research.global_formulation.compact_distances import correlations,root
    L,U = correlations(('A',n))
    t = [2*w/(1+w*w) for w in W]
    lo = [x-radius for x in t]
    hi = [x+radius for x in t]
    assert min(lo)>0 and max(hi)<1 and min(1-x*x for x in hi)>3*radius**2
    A = [root(1-x*x) for x in hi]
    B = [root(1-x*x,True) for x in lo]
    rows = []
    for i in range(n):
        rows.append(({i:Q(1)},max(lo[i]-Q(11,20)*B[i],lo[i]/(1+B[i]))))
    for i,j in combinations(range(n),2):
        g = max(Q(0),(lo[i]*lo[j]-U[i][j])/(B[i]*B[j]))
        G = (hi[i]*hi[j]-L[i][j])/(A[i]*A[j])
        assert g<=G
        b = (Q(505,1000) if n==9 else Q(595,1000)) if faces and g>Q(1,2) else Q(0)
        meeting = 2*(1-g)*(1-b)
        disjoint = 4*(G-1)/(G+1)
        limit = root(max(meeting,disjoint),True)
        rows.append(({i:1/B[i],j:1/B[j]},lo[i]/B[i]+lo[j]/B[j]-limit))
    # Select nonnegative integer multiples. Only the final exact
    # Cauchy comparison against the upper correlation enclosure counts.
    def dot(v,w):
        return sum(a*b*U[i][j] for i,a in v.items() for j,b in w.items())
    K = [[float(dot(v,w)) for w,z in rows] for v,y in rows]
    d = [float(y) for v,y in rows]
    u = [0.0]*len(rows)
    for _ in range(250):
        for i in range(len(u)):
            u[i] = max(0,u[i]+(d[i]-sum(a*b for a,b in zip(u,K[i])))/K[i][i])
    c = {}
    value = Q(0)
    support = []
    for weight,(row,rhs) in zip(u,rows):
        a = round(10**5*weight)
        assert a>=0
        if a:
            support.append((tuple(i+1 for i in row),a))
            value += a*rhs
            for i,t in row.items():
                c[i] = c.get(i,Q(0))+a*t
    assert value>0
    return value*value/dot(c,c),support


def point(P,n,W,x,price):
    from research.global_formulation import compact_conditional_moments as M
    from check_compact_joint_optima import chain
    v = chain(P,n)
    d,D = f'A{n}',('A',n)
    for key in ('E_'+d,'cost_none_'+d,'slot_0_0_2'):
        v[key] = price
    for i,w in enumerate(W):
        v[f'Z_{d}_{i}'] = M.t(w)
        v[f'X_{d}_{i}'] = x[i]
        v[f'wall_scale_{d}_{i}'] = (1-w*w)/(1+w*w)
    for k,f in M.atom(M.scopes(n,D),D,W).items():
        if k in v:
            v[k] = f
    return v


def main():
    if not os.environ.get('COXETER_CHECK_OWNER') or not __debug__:
        raise RuntimeError('Use serial watchdog and assertions')
    p = argparse.ArgumentParser()
    p.add_argument('--test-only',action='store_true')
    p.add_argument('--args9',nargs=3,type=int)
    p.add_argument('--args10',nargs=3,type=int)
    a = p.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic
    from research.global_formulation.compact_distance_coupling import verify_lower
    tree = ROOT/'results/compact_distance_20261223'
    bound = tree/'jointbounds/result.json'
    rec = json.loads(bound.read_text())
    files = [Path(__file__).resolve(),bound,*[ROOT/u for u in rec['inputs']],
             ROOT/'research/global_formulation/compact_label_moments.py']
    def sha(f):
        return sha256(f.read_bytes()).hexdigest()
    def bindings():
        return {str(f.relative_to(ROOT)):sha(f) for f in files}
    before = bindings()
    assert all(before[f]==h for f,h in rec['inputs'].items())
    print('bindings',before,flush=True)
    ok = True
    for n in (9,10):
        choice = getattr(a,'args'+str(n))
        if not a.test_only and not choice:
            choice = (7,4,3) if n==9 else (5,4,6)
        patterns = [choice] if choice else [(m,p,q) for m in range(3,10)
                    for p in range(2,7) for q in range(2,16)]
        trials = []
        rejects = {}
        for triple in patterns:
            W,C = model(n,*triple)
            u = constraints(n,W,C)
            if isinstance(u,str):
                rejects[u] = rejects.get(u,0)+1
                continue
            E,x,cost,nat = u
            trials.append((E,tuple(triple),W,x,cost,nat))
        trials.sort()
        print(n, 'tested',len(patterns),'survivors',len(trials),'rejects',rejects,flush=True)
        for E,m,W,x,cost,nat in trials[:6]:
            print(n,m,'energy',round(float(E),7),'X',[round(float(u),4) for u in x[:5]],
                  'path',round(float(cost),5),'native',round(float(nat),5),flush=True)
        if a.test_only:
            continue
        assert trials
        E,m,W,x,cost,nat = trials[0]
        price = E
        assert price<1 and cost>Q('.02')
        nearby(n,W,m)
        for flag in (False,True):
            v,support = price_certificate(n,W,Q(1,10000),flag)
            print('price',n,flag,float(v),support,flush=True)
            assert v>Q(113 if n==9 else 118,100)
        for role in ('lp','sdp'):
            path = tree/f'n{n}'/('joint'+role)
            target = rec['checks'][str(n)+role]
            assert target['matrix']==sha(path/'model.json')
            assert target['lower_certificate']==sha(path/'lower.json')
            P = conic.read_model(path/'model.json')
            verify_lower(P,n,json.loads((path/'lower.json').read_text()))
            v = point(P,n,W,x,price)
            obj = {k:Q(u) for k,u in json.loads((path/'objective.json').read_text()).items()}
            assert 1-conic.value(obj,v)==price
            bad = []
            for B in P['blocks']:
                try:
                    conic.psd_pivots([[conic.value(e,v) for e in row] for row in B['entries']])
                except ValueError:
                    bad.append(B['name'])
            if bad:
                print('open',n,role,len(bad),bad[:15],flush=True)
                ok = False
            else:
                h = conic.check_point(P,v)
                print('checked',n,role,m,price,h['candidate_sha256'],len(h['blocks']),flush=True)
            del P
            gc.collect()
    assert before==bindings() and ok


if __name__=='__main__':
    main()
