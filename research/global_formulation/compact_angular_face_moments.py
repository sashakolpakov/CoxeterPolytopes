"""Shared wall products at each face rank, with one marked connected component."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, combinations
from math import comb

from . import compact_angular_walks as walks
from . import compact_angular_inradius as ir
from .compact_angular_flag_volume import am, combine, join, series, tm
from .compact_angular_links import curv, pool

DESCRIPTION = "research/global_formulation/compact_angular_face_moments.md"
SUPPLEMENTS = (walks.DESCRIPTION, ir.DESCRIPTION, series.DESCRIPTION, *ir.SUPPLEMENTS,
               "research/global_formulation/compact_angular_inradius.py",
               "research/global_formulation/compact_angular_walks.py",
               "research/global_formulation/compact_angular_weighted.py",
               "research/global_formulation/compact_angular_weighted.md",
               "research/global_formulation/compact_angular_face_series.py",
               "research/global_formulation/compact_angular_links.py",
               "research/global_formulation/compact_angular_curvature.py")
BOND = ("bond",)
K = Q(809,1000)


def signature(G, nodes, i, j):
    """Canonical unordered pair on an edge-labelled tree."""
    def visit(x, p):
        return (int(x == i)+int(x == j),
                tuple(sorted((a,visit(y,x)) for y,a in G[x].items() if y != p and y in nodes)))
    return min(visit(x,None) for x in nodes)


@lru_cache(None)
def orbits(T):
    G = curv.weights(T)
    codes, parts = {}, defaultdict(list)
    for i,j in combinations_with_replacement(range(T[1]),2):
        if T == am.BIG and i != j:
            continue
        sig = signature(G,G,i,j)
        rep = codes.setdefault(sig,(T,i,j))
        parts[rep].append((i,j))
    return dict(parts), codes


def types(r):
    # The dihedral tags are appended by schema even at rank one.
    return [T for T in tm.census(r)[0] if T[1]<=r]


def labels(r):
    for T in types(r):
        yield from orbits(T)[0]
    if r >= 2:
        yield BOND


@lru_cache(None)
def internal(T,i,j):
    """All deletions in T preserving connectedness between i and j."""
    G = curv.weights(T)
    ans = Counter()
    for x in set(G)-{i,j}:
        component = {i}
        queue = [i]
        for u in queue:
            for y in G[u]:
                if y != x and y not in component:
                    component.add(y)
                    queue.append(y)
        if j in component:
            U, = curv.split(G,component)
            if pool(U)==am.BIG and i!=j:
                continue
            sig = signature(G,component,i,j)
            ans[orbits(pool(U))[1][sig]] += 1
    return ans


def step(r,key):
    if key == BOND:
        return {key:r-2} if r>2 else {}
    T,i,j = key
    ans = internal(T,i,j).copy()
    if T[1]<r:
        ans[key] += r-T[1]
    assert all(v>0 for v in ans.values())
    return ans


def name(r,key):
    return join("fmatrix",r,*key)


def vertex(n,key):
    T,i,j = key
    levels = [c for c,types in am.scope(n,False).items() if T in types]
    assert levels
    if T == am.BIG:
        return combine(*((2,{join("energy",c,T):1}) for c in levels),
                       *((-1,{join("axis",c,T,a):1}) for c in levels for a in range(2)))
    return {join("wall",c,T,a,b):1 for c in levels for a,b in orbits(T)[0][key]}


@lru_cache(None)
def kernels(T):
    """Sum walk coefficients by endpoint orbit. Separate the H bond of label five."""
    assert T != am.BIG
    values = defaultdict(Counter)
    for J, bounds in walks.coefficients(T).items():
        group = 0 if len(J)==2 and T[0]=="H" and J==(0,1) else len(J)
        for side,A in enumerate(bounds):
            for i,j in combinations_with_replacement(J,2):
                values[group,side][i,j] += A[i][j]*(1+(i!=j))
    prices = {}
    for (group,side),row in values.items():
        val = {}
        for key,orb in orbits(T)[0].items():
            # Rounded lower and upper bounds need not respect relabelling.
            a = (max if side else min)(row[p] for p in orb)
            if a:
                val[key] = a
        prices[group,side] = val
    return prices


def kernel(r,k,side):
    p = {}
    for T in types(r):
        if T == am.BIG:
            if k == 1:
                p[T,0,0] = 1
        else:
            p.update(kernels(T).get((k,side),{}))
    if k == 2:
        p[BOND] = 1
    return p


def apply(values,prices):
    return combine(*((a,values[key]) for key,a in prices.items()))


def walk(n,k,d):
    m = n-k
    assert d <= m
    if d == 0:
        return {join("walk_vertex",m):1}
    if d == 1:
        return {join("walk_vertex",m):Q(m,2)}
    return {join("walks",m,"face",d):1}


def lift(n, ordinary=False):
    """q[r,k] counts incident k-faces with the final rank-r mark."""
    q, variables = {}, []
    for d in range(n):
        r = n-d
        base = {}
        for key in labels(r):
            if ordinary:
                if key == BOND:
                    continue
                T,i,j = key
                if i == j:
                    base[key] = {join("face_single",r,U):len(orbits(T)[0][key])
                                 for U in curv.schema(r) if pool(U)==T}
                continue
            if d or key == BOND:
                x = name(r,key)
                variables.append(x)
                base[key] = {x:1}
            else:
                base[key] = vertex(n,key)
        q[r,d] = base
        for k in range(d):
            parts = defaultdict(list)
            for key,value in q[r+1,k].items():
                for target,a in step(r+1,key).items():
                    parts[target].append((Q(a,d-k),value))
            assert parts.keys() == base.keys()
            q[r,k] = {key:combine(*terms) for key,terms in parts.items()}
    return variables,q


def extension(n):
    assert n in (8,9,10)
    variables,q = lift(n)
    _,ordinary = lift(n,True)
    rows = []

    def put(label,*terms,kind="ge"):
        a = combine(*terms)
        if a:
            rows.append((kind,"fm_"+label,a))

    def enclosure(label,form,low,high):
        if low == high:
            put(label,(1,form),(-1,low),kind="eq")
        else:
            put(label+"_min",(1,form),(-1,low))
            put(label+"_max",(-1,form),(1,high))

    def matrices(r,tag,values,counts):
        for T in types(r):
            first = (T,0,0)
            count = combine((Q(1,len(orbits(T)[0][first])),counts[first]))
            for key,orb in orbits(T)[0].items():
                put(join("floor",tag,*key),(1,values[key]),(-ir.RHO*len(orb),count))
            if T == am.BIG:
                continue
            entries = {p:(Q(1,len(orb)),values[key])
                       for key,orb in orbits(T)[0].items() for p in orb}
            for a,b in combinations(range(T[1]),2):
                ca,va = entries[a,a]
                cb,vb = entries[b,b]
                cc,vc = entries[a,b]
                for j,t in enumerate((Q(1,2),Q(1),Q(2))):
                    put(join("square",tag,T,a,b,j),(ca,va),(t*t*cb,vb),(-2*t*cc,vc))
        if r>=2:
            put(join("bond",tag),(1,values[BOND]),(-1,apply(values,kernel(r,0,0))),
                (-K*K/(1-K*K),values[am.BIG,0,0]),
                (-K*ir.RHO/(1-K*K),counts[am.BIG,0,0]))

    for d in range(n):
        r = n-d
        base = q[r,d]
        matrices(r,join("top",r),base,ordinary[r,d])
        if not d:
            I = am.BIG
            levels = [c for c,types in am.scope(n,False).items() if I in types]
            w = combine(*((1,{join("axis",c,I,i):1}) for c in levels for i in range(2)),
                        *((-1,{join("energy",c,I):1}) for c in levels))
            enclosure("vertex_bond",combine((1,base[BOND]),(-1,w)),
                      *(apply(base,kernel(r,0,s)) for s in range(2)))
        for k in range(1,r+1):
            enclosure(join("slice",r,k),walk(n,k,d),
                      *(apply(base,kernel(r,k,s)) for s in range(2)))
        if not d:
            continue
        for key in base:
            put(join("euler",r,*key),(-1,base[key]),
                *(((-1)**k,q[r,k][key]) for k in range(d+1)),kind="eq")
        for j in range(1,d//2+1):
            low = int(d-j>=4)
            if j == 1:
                low = max(low,(d+3)//4-1)
            if j == 2 and d >= 9:
                low = 2
            def residual(f):
                return {key:combine((-low,a),
                     *(((-1)**(k-j)*comb(k+1,j),f[r,k][key]) for k in range(j,d+1)),
                     (-1,f[r,j-1][key])) for key,a in f[r,d].items()}
            values = residual(q)
            for key,form in values.items():
                put(join("g",r,j,*key),(1,form))
            matrices(r,join("g",r,j),values,residual(ordinary))
    return variables,rows


def control(fixture):
    """Direct face stars and Möbius inversion on all nonempty H8 faces."""
    sample = fixture.example()
    F,_,dot,walls,G,vertices,_,_,_ = sample
    z,center = ir.compact_incenter_example.center(sample)
    delta = -dot(z,z)
    f = [-dot(z,x) for x in walls]
    assert min((x*x/2-ir.RHO*delta).sign() for x in f) >= 0
    n = 8
    data = defaultdict(lambda:F(0))
    faces = {frozenset(J) for I in vertices for J in walks.subsets(I)}
    weights = {}
    obs = defaultdict(lambda:F(0))
    flags = 0
    diagrams = {I:am.match_components(I,G,types(n)) for I in faces}
    for I in sorted(faces,key=len):
        r,d = len(I),n-len(I)
        L = sorted(I)
        A = fixture.inverse([[G[i][j] for j in L] for i in L],F) if r else []
        value = delta + sum((f[i]*f[j]*A[x][y] for x,i in enumerate(L)
                             for y,j in enumerate(L)),F(0))
        for J in walks.subsets(I):
            if len(J)<r:
                value -= weights[frozenset(J)]
        assert value.sign() >= 0
        weights[I] = value
        if not r:
            continue
        for J in walks.subsets(I):
            if len(J) and weights[frozenset(J)].sign() and d != 1:
                m = n-len(J)
                x = join("walk_vertex",m) if not d else join("walks",m,"face",d)
                data[x] += weights[frozenset(J)]
        parts = diagrams[I]
        c = len(parts)
        # Compute all counts in this face before any transport by deletion.
        counts = Counter(n-len(K) for K in faces if I<=K)
        flags += sum(counts.values())
        for T,L in parts:
            data[join("face_single",r,T)] += delta
            for key,orb in orbits(T)[0].items():
                a = sum((f[L[i]]*f[L[j]]/2 for i,j in orb),F(0))
                for k,mult in counts.items():
                    obs[r,k,key] += a*mult
                if d:
                    data[name(r,key)] += a
                elif T != am.BIG:
                    for i,j in orb:
                        data[join("wall",c,T,i,j)] += f[L[i]]*f[L[j]]/2
            if T == am.BIG and not d:
                a,b = L
                e = weights[frozenset(L)] + (f[a]*f[a]+f[b]*f[b])/2
                data[join("energy",c,T)] += e
                for j in range(2):
                    data[join("axis",c,T,j)] += e-f[L[1-j]]*f[L[1-j]]/2
        for i,j in combinations(I,2):
            if (G[i][j]*G[i][j]-2).sign() > 0:
                w = weights[frozenset((i,j))]
                data[name(r,BOND)] += w
                for k,mult in counts.items():
                    obs[r,k,BOND] += w*mult
    cols,rows = extension(n)
    assert all(data[x].sign()>=0 for x in cols)
    checked = 0
    for (r,k),forms in lift(n)[1].items():
        for key,a in forms.items():
            assert am.element_value(a,data,F)==obs[r,k,key], (r,k,key)
            checked += 1
    for kind,label,a in rows:
        v = am.element_value(a,data,F)
        assert (v.sign() == 0 if kind=="eq" else v.sign() >= 0), (kind,label,v.encoded())
    return dict(variables=len(cols),rows=len(rows),nonempty_faces=len(faces),
                face_incidences=flags,marked_incidence_forms=checked,
                connected_supports=sum(w.sign()>0 for I,w in weights.items() if I),center=center)
