"""Necessary moments from the retained D8 and every spherical D9-edge extension."""

from collections import Counter
from fractions import Fraction as Q

from . import data
from .compact_distances import Row, inverse, root
from .compact_e8_opening_rows import parts, shape


DESCRIPTION = "research/global_formulation/compact_d9_retained.md"


def bounds(graph, ignore):
    candidates = []
    families = [(k,n) for k,first in (("A",3),("B",3),("D",4)) for n in range(first,len(graph)+1)]
    families += [("E",n) for n in (6,7,8) if n<=len(graph)]+[("H",3),("H",4),("F",4)]
    for k,n in families:
        template = data.graph(k,n)
        upper = inverse((k,n),True)
        heavy = {"B":{n-2,n-1},"F":{1,2},"H":{0,1}}.get(k,set())
        for w in range(n):
            if heavy and w not in heavy:
                continue
            required = Counter(shape(template,component) for component in parts(template,w))
            diagonal = Q(n if w==n-1 else 2*(w+1)) if k=="B" else upper[w][w]
            candidates.append((required,Q(-(-1024*diagonal//1),1024)))
    results = []
    for i in range(len(graph)):
        groups = [p for p in parts(graph,i) if not p & ignore.get(i,set())]
        available = Counter(shape(graph,p) for p in groups)
        q = max([Q(1)]+[value for req,value in candidates if req<=available])
        results.append((q,[next(iter(p)) for p in groups if len(p)==1]))
    return results


def forms(parent):
    variables = set(parent["variables"])
    def v(name):
        assert name in variables,name
        return Row({name:Q(1)})
    ges = {}
    def ge(name, row):
        ges["d9_retained_"+name] = dict(row)
    m = v("N_D9")
    g = data.graph("D",9)
    C = inverse(("D",9))
    phi = (1+root(5,True))/2
    regular = bounds(g,{1:{0}}) # the second wall is perpendicular to n1
    assert regular[1]==(8,[])
    for i,(q,isolated) in enumerate(regular):
        t = v(f"T_D9_{i}")
        tt = v(f"time_product_D9_{i}_{i}")
        r = m-2*v(f"Y_D9_{i}")
        norm = v(f"normal_product_D9_{i}_{i}")
        scale = v(f"wall_scale_D9_{i}")
        nq = (q-1)*(m-tt)-norm
        sq = root(q,True)*r-scale
        if isolated:
            ge(f"absolute_norm_{i}",nq+4*m/C[i][i])
            ge(f"absolute_scale_{i}",sq+2*m/root(C[i][i]))
        for j in isolated:
            cross = v(f"transverse_D9_{i}_{j}")
            nq += 2*root(C[j][j]/C[i][i],True)*cross
            sq += root(C[j][j],True)*cross
        ge(f"extension_norm_{i}",nq)
        ge(f"extension_scale_{i}",sq)
        for j in range(9):
            if j==i or j in isolated:
                continue
            spread = root((q-1)*(1-C[i][j]**2/(C[i][i]*C[j][j])),True)
            ge(f"extension_direction_{i}_{j}",spread*r-v(f"transverse_D9_{i}_{j}"))
        if not i:
            continue
        tilt = v(f"transverse_D9_{i}_0")
        rho2 = C[i][0]**2/(C[i][i]*C[0][0])
        rho = root(rho2)
        for a in (Q(0),Q(1,8),Q(1,4),Q(1,2)):
            ge(f"d8_norm_{i}_{a.numerator}_{a.denominator}",
               phi*tt-m-norm-((rho2-a*a)*m+2*(rho+a)*tilt)/phi)
        ge(f"d8_time_{i}",tt-(1+rho2/phi)*m/phi)
        ratio2 = phi-1-rho2/phi
        ge(f"d8_scale_{i}",root(ratio2,True)*t-scale)
        ge(f"d8_distance_{i}",v(f"Z_D9_{i}")-m/root(1+ratio2,True))
        time_cross = v(f"time_product_D9_0_{i}")
        ge(f"pure_first_cross_{i}",time_cross-rho*m-tilt)
        if i>1:
            second = v(f"transverse_D9_{i}_1")
            invroot2 = root(Q(1,2))
            ge(f"first_normal_{i}",root(2,True)*tilt-second)
            # Only a wall also closing axis two can be perpendicular to both
            # first end walls. The completed mask restriction rules it out
            # for axes four and later; for axis three keep the actual tie.
            tie = m-v("distinct_D9_1_2") if i==2 else Row()
            ge(f"first_ends_{i}",time_cross-rho*m-invroot2*second
               -Q(7,16)*invroot2*scale+Q(7,16)*root(Q(1,2),True)*tie)
    return {}, ges


def controls(fixture):
    case = fixture.example() if hasattr(fixture,"example") else fixture
    F,_,dot,_,G,vertices,rays,norms,actual = case
    g = data.graph("E",8)
    regular = bounds(g,{})
    C = inverse(("E",8))
    checked = {}
    for idx in actual:
        S = vertices[idx]
        neighbors = {i:{j for j in S if j!=i and G[i][j].sign()} for i in S}
        hub, = [i for i in S if len(neighbors[i])==3]
        arms = []
        for start in neighbors[hub]:
            arm = [hub,start]
            while len(neighbors[arm[-1]])==2:
                nxt, = neighbors[arm[-1]]-{arm[-2]}
                arm.append(nxt)
            arms.append(arm[1:])
        V = [hub,*[k for arm in sorted(arms,key=len,reverse=True) for k in arm]]
        assert all(sum((C[i][j]*G[V[j]][V[k]]/2 for j in range(8)),F(0))==int(i==k)
                   for i in range(8) for k in range(8))
        opposites = []
        for i in range(8):
            S0 = set(V)-{V[i]}
            end, = [j for j,u in enumerate(vertices) if j!=idx and S0<=set(u)]
            w, = set(vertices[end])-S0
            beta = [-G[k][w]/2 for k in V]
            slopes = [sum((C[a][b]*beta[b] for b in range(8)),F(0)) for a in range(8)]
            ell2 = F(C[i][i])/(slopes[i]*slopes[i])
            z = dot(rays[idx],rays[end])
            rr = norms[idx]*norms[end]/(z*z)
            tilt2 = ell2-rr
            q,isolated = regular[i]
            support = [k for k in range(8) if k!=i and beta[k].sign()]
            if len(support)==1 and support[0] in isolated:
                assert (4/C[i][i]-tilt2).sign()>=0
            else:
                assert (rr*(q-1)-tilt2).sign()>=0
            opposites.append((w,beta,slopes,ell2,tilt2,support))
        first,_,_,_,_,support = opposites[6]
        assert not support
        retained = 0
        for w,beta,slopes,ell2,tilt2,_ in opposites:
            if w==first:
                continue
            axis2 = ell2*slopes[6]*slopes[6]/C[6][6]
            cost = sum((beta[i]*slopes[i] for i in range(8)),F(0))-slopes[6]*slopes[6]/C[6][6]
            assert cost*ell2==1+tilt2-axis2
            assert (cost-F(Q(3,4),Q(1,4))).sign()>=0
            retained += 1
        assert retained
        checked[str(idx)] = dict(spherical_axes=8, d7_projections=retained)
    assert len(checked)>=2
    return {"measured_vertices":checked,"second_regular_diagonal":str(bounds(data.graph("D",9),{1:{0}})[1][0])}
