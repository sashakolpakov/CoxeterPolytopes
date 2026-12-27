"""Corner charges on a single polygon, summed by the full retaining type."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb

from . import compact_angular_face_series as series
from . import compact_angular_short_corners as local
from .compact_angular_face_series import am, curv, combine, join

DESCRIPTION = "research/global_formulation/compact_angular_short_slices.md"
SUPPLEMENTS = tuple(sorted(set((
    local.DESCRIPTION, *local.SUPPLEMENTS, series.DESCRIPTION, *series.SUPPLEMENTS,
    "research/global_formulation/compact_angular_short_corners.py",
    "research/global_formulation/compact_angular_face_series.py",
    "research/global_formulation/compact_angular_signs.py",
    "research/global_formulation/compact_angular_balanced_bond.md",
    "research/global_formulation/compact_angular_parity_ridges.md"))))


@lru_cache(None)
def piece(T, i, j=None):
    """Delete i, and optionally j. For one deletion, root at the remaining side separately."""
    G = curv.weights(T)
    return series.monomial(curv.split(G, set(G)-{i,j}))


@lru_cache(None)
def rooted(T, i, j=None):
    """Type at a side of the polygon. Root at i after deleting j, if specified."""
    G = curv.weights(T)
    assert i!=j
    def visit(v, parent):
        return tuple(sorted((m,visit(w,v)) for w,m in G[v].items() if w!=parent and w!=j))
    return visit(i,None)


@lru_cache(None)
def pairs(n, V):
    # One term of the complete component polynomial, with implied singletons.
    components = V+(curv.A1,)*(n-series.weight(V))
    axes = [(a,i) for a,T in enumerate(components) for i in range(T[1])]
    out = []
    for (k,(a,i)),(l,(b,j)) in combinations(enumerate(axes),2):
        T, U = components[a],components[b]
        retained = [W for h,W in enumerate(V) if h!=a and h!=b]
        if a==b:
            retained.extend(piece(T,i,j))
            left, right = rooted(T,i,j),rooted(T,j,i)
            heavy = curv.weights(T)[i].get(j,2)>=4
        else:
            retained.extend(piece(T,i))
            retained.extend(piece(U,j))
            left, right = rooted(T,i),rooted(U,j)
            heavy = False
        R = tuple(sorted(retained))
        assert series.weight(R)<=n-2
        out.append((R,left,right,heavy,(k,l)))
    assert len(out)==comb(n,2)
    return out


def marked_system(n):
    """For each short length and R, build the possible transitions at marked corners."""
    graphs = defaultdict(lambda: defaultdict(set))
    masks = {}
    for T, data in local.prices(n).items():
        allowed = data["surviving"]
        V = (T,)
        assert len(V)==1 and T[1]>=n-1
        masks[V] = {}
        for R,a,b,_,ij in pairs(n,V):
            possible = {5}
            possible.update(t for t in (3,4) if ij in allowed[t])
            masks[V][ij] = possible
            for t in possible:
                graphs[t,R][a].add(b)
                graphs[t,R][b].add(a)
    return graphs,masks


def comparisons(n, witnesses=None):
    """Use the same marked adjacency graph for every physical polygon of type R."""
    graphs, masks = marked_system(n)

    @lru_cache(None)
    def reach(t,R,a,k):
        if k==0:
            return frozenset((a,))
        return frozenset(v for u in reach(t,R,a,k-1) for v in graphs[t,R].get(u,()))

    @lru_cache(None)
    def mixed_cost(t,R,a,b,heavy):
        # Here there is at least one unmarked corner. A sole such corner
        # would force a path through t-1 marked corners. Their graph must
        # allow all mixed choices, including their unknown neighbors.
        m = 1+int(a not in graphs[5,R])+int(b not in graphs[5,R])
        if b not in reach(5,R,a,t-1) or (n==10 and t==3 and not heavy):
            m = max(m,2)
        return m

    rows = defaultdict(Counter)
    for V in series.indices(n):
        for R,a,b,heavy,ij in pairs(n,V):
            if (5,R) not in graphs:
                continue
            if V in masks:
                sizes = [(t,t) for t in masks[V][ij] if b in reach(t,R,a,t-1)]
            else:
                sizes = [(t,mixed_cost(t,R,a,b,heavy)) for t in (3,4,5)]
            for d in (4,5,6):
                price = max([Q()]+[Q(d-t,m) for t,m in sizes if t<d])
                rows[d,R][V] += 1+price
                if witnesses is not None:
                    witnesses[d,V,ij] = 1+price
    return rows


def parity(n):
    """Pay a triangle only at an unmarked corner with a heavy bond."""
    table = {9:{("B",7):(("B",9),("B",8)),("D",7):(("D",9),("D",8),("E",8)),
                ("E",7):(("E",8),)},10:{("D",8):(("D",10),("D",9))}}
    for R,types in table.get(n,{}).items():
        H = {join("face_single",n,T):1 for T in types}
        U = {join("face_single",n,R):1}
        N = {join("face_single",n-2,R):1}
        heavy = {series.column(n,tuple(sorted([R,L]))):1
                 for L in (("B",2),curv.I5,curv.I6,curv.IINF)}
        yield "ge",join("short_parity",n,R),combine((1,H),(1,U),(1,heavy),(-4,N))
        acute = {join("face_single",n,T):1 for T in types if T[1]==n}
        yield "ge",join("short_even",n,R),combine((1,H),(2,U),(2,acute),(-6,N))


def rows(n):
    assert n in (8,9,10)
    s = n-2
    counts = series.transfers(n,False)
    yield from parity(n)
    for (d,R),prices in sorted(comparisons(n).items()):
        row = combine((-d,counts[s,R,2]),*((p,counts[n,V,0]) for V,p in prices.items()))
        yield "ge",join("short_sides",d,s,*R),row
    if n==9:
        four = {join("face_single",n,("B",r)):1 for r in range(2,8)}
        four[join("face_single",n,("F",4))] = 1
        four[join("face_single",2,("B",2))] = -2
        yield "ge","short_four_ridge",four
    if n>=9:
        yield "ge",join("short_two_unmarked",n),{
            join("face_units",n):1,"face_units_0":-2,
            **{join("face_single",n,T):-1 for T,_ in local.marked(n)}}


def reversal_control(fixture):
    """Verify the dual-vector prices on every eligible reverse attachment."""
    F = fixture.field(2)
    cosine = {2:F(),3:F(Q(1,2)),4:F(0,Q(1,2))}
    record = {}
    for n in (7,9,10):
        if n==7:
            allowed = {("B",7),("B",6)}
        else:
            allowed = {T for T,_ in local.marked(n) if T[0]!="B"}
        for T in sorted(allowed):
            G = local.vertex(n,T)
            I = range(n)
            gram = [[F(int(i==j))-cosine[G[i].get(j,2)] for j in I] for i in I]
            C = fixture.inverse(gram,F)
            # (zero-based node, lower squared length cosine, prefix in thousandths)
            if T[0]=="E":
                tests = [(0,76**2,7644),(3,16**2,3253),(4,49,1732)]
            elif T[1]==n:
                tests = [(1,18,1110),(2,100,1560)]
                if n==7:
                    tests += [(4,256,2100),(5,361,2320)]
                else:
                    tests += [(n-3,(3*(n-2)+1)**2,2520 if n==9 else 2710)]
            else:
                tests = [(0,9,707),(1,36,1195)]
                tests += [{7:(4,256,2100),9:(5,256,2300),10:(6,Q(1369,4),2500)}[n]]
            positions = [i for i,_,_ in tests]
            target = [F(Q(b,1000)) for _,_,b in tests]
            scale = 1 if T[0]=="E" else 2
            K = [[C[i][j]/scale for j in positions] for i in positions]
            D = fixture.inverse(K,F)
            multiplier = [sum((x*y for x,y in zip(row,target)),F()) for row in D]
            assert all(x.sign()>0 for x in multiplier)
            norm = sum((x*y for x,y in zip(target,multiplier)),F())
            assert (norm-1).sign()>0, (n,T,norm.encoded())
            reversals = {}
            for r,(i,L,b) in enumerate(tests):
                diag = K[r][r]
                z = target[r]*target[r]
                assert (diag-z).sign()>0 and (L*(diag-z)*(diag-z)-(diag+z)*(diag+z)).sign()>=0
                assert any((K[r][k]*K[r][k]-diag*x*x).sign()<0 for k,x in enumerate(target))
                seen = 0
                for a in local.attachments(G,i,allowed):
                    if n==7:
                        tip = T[1]-1
                        assert i!=tip
                        changed = local.replace(G,i,a)
                        if list(changed[tip].values())!=[4]:
                            continue
                    # Inverse of the common principal Gram by inverse deletion.
                    u = [cosine[G[i].get(j,2)] for j in I]
                    v = [cosine[m] for m in a]
                    def pair(x,y):
                        return sum((x[j]*(C[j][k]-C[j][i]*C[k][i]/C[i][i])*y[k]
                                    for j in I if x[j].sign() for k in I if y[k].sign()),F())
                    s,t = 1-pair(u,u),1-pair(v,v)
                    h = 1+pair(u,v)
                    assert s.sign()>0 and t.sign()>0
                    assert (h*h-L*s*t).sign()>=0,(n,T,i,a)
                    seen += 1
                assert seen>0
                reversals[str(i)] = seen
            record[join(n,T)] = dict(norm=norm.encoded(),reversals=reversals)
    return record


def control(fixture):
    _,_,_,_,G,vertices,*_ = fixture.example()
    types = sorted(set(t for group in am.scope(8,False).values() for t in group))
    data = Counter()
    polygons = defaultdict(list)
    for I in vertices:
        parts = sorted(am.match_components(I,G,types),key=lambda t:(t[0]==curv.A1,t[0]))
        ordered = tuple(i for _,axis in parts for i in axis)
        V = series.monomial(T for T,_ in parts)
        for mu in series.subset_counts(V):
            data[series.column(8,mu)] += 1/series.scale(mu)
        actual = Counter()
        for J in combinations(sorted(I),6):
            released = tuple(i for i,x in enumerate(ordered) if x not in J)
            polygons[J].append((V,released))
            R = series.monomial(T for T,_ in am.match_components(J,G,types))
            actual[R] += 1
        assert actual==Counter(R for R,*_ in pairs(8,V))
    witnesses = {}
    prices = comparisons(8,witnesses)
    checked = 0
    for J,vs in polygons.items():
        R = series.monomial(T for T,_ in am.match_components(J,G,types))
        for mu in series.subset_counts(R):
            data[series.column(6,mu)] += 1/series.scale(mu)
        for d in (4,5,6):
            if (d,R) in prices:
                assert sum(witnesses[d,V,ij] for V,ij in vs)>=d, (J,d,vs)
                checked += 1
    tests = list(rows(8))
    for op,tag,row in tests:
        assert op=="ge" and series.value(row,data)>=0, tag
    assert checked>0
    return dict(rows=len(tests),variables=0,h8_polygons=len(polygons),reversals=reversal_control(fixture),
                retained_comparisons=checked,corner_occurrences=comb(8,2)*len(vertices))
