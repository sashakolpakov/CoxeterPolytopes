"""All retained spherical extensions at an E8 plus singleton endpoint."""

from collections import Counter
from fractions import Fraction as Q

from . import data
from .compact_distances import Row, inverse, root


DESCRIPTION = "research/global_formulation/compact_e8_opening_rows.md"


def shape(graph, nodes):
    def rooted(i, previous):
        return tuple(sorted(rooted(j,i) for j in graph[i]&nodes if j != previous))
    return min(rooted(i,None) for i in nodes)


def parts(graph, removed):
    unseen = set(range(len(graph)))-{removed}
    groups = []
    while unseen:
        group = {min(unseen)}
        while True:
            new = set.union(*(graph[i] for i in group)) & unseen
            if new <= group:
                break
            group.update(new)
        groups.append(group)
        unseen -= group
    return groups


def thresholds():
    graph = data.graph("E",8)
    families = [(kind,r) for kind,start in (("A",3),("B",3),("D",4)) for r in range(start,10)]
    families += [("E",r) for r in (6,7,8)]+[("F",4),("H",3),("H",4)]
    candidates = []
    for kind,r in families:
        g = data.graph(kind,r)
        upper = inverse((kind,r),True)
        heavy = {"B":{r-2,r-1},"F":{1,2},"H":{0,1}}.get(kind,set())
        for w in range(r):
            if heavy and w not in heavy:
                continue
            deleted = Counter(shape(g,p) for p in parts(g,w))
            value = upper[w][w]
            if kind=="B":
                value = Q(r if w==r-1 else 2*(w+1))
            candidates.append((deleted,Q(-(-1024*value//1),1024)))
    bounds = []
    for i in range(8):
        groups = parts(graph,i)
        available = Counter(shape(graph,p) for p in groups)
        available[()] += 1  # the separate physical singleton
        q = max([Q(1)]+[value for required,value in candidates if required <= available])
        internal = [next(iter(p)) for p in groups if len(p)==1]
        bounds.append((q,internal))
    assert bounds[4] == (4,[]) and bounds[6] == (8,[]) and bounds[7] == (16,[])
    return bounds


def forms(parent):
    variables = set(parent["variables"])
    def v(name):
        assert name in variables,name
        return Row({name:Q(1)})
    m = v("N_E8")
    singleton_t = v("T_A1_0")
    singleton_tt = v("time_product_A1_0_0")
    C = inverse(("E",8))
    bounds = thresholds()
    phi = (1+root(5,True))/2
    ges = {}
    def ge(name,row):
        ges["e8_opening_"+name] = dict(row)
    for i,(q,internal) in enumerate(bounds):
        scale = v(f"wall_scale_E8_{i}")
        norm = v(f"normal_product_E8_{i}_{i}")
        r = m-2*v(f"Y_E8_{i}")
        tt = v(f"time_product_E8_{i}_{i}")
        t = v(f"T_E8_{i}")
        rr = m-tt
        ge(f"cost_time_square_{i}",tt-m/phi)
        ge(f"cost_time_{i}",t-m/root(phi,True))
        ge(f"cost_norm_{i}",phi*tt-m-norm)
        ge(f"cost_scale_{i}",root(phi-1,True)*t-scale)
        ge(f"cost_distance_{i}",v(f"Z_E8_{i}")-m/root(phi,True))
        ge(f"singleton_square_{i}",(3+phi)*singleton_tt-rr-norm)
        ge(f"singleton_scale_{i}",root(3+phi,True)*singleton_t-scale)
        for a in (Q(0),Q(1,16),Q(1,8),Q(1,4),Q(1,2)):
            ge(f"singleton_time_{i}_{a.numerator}_{a.denominator}",
               (1+3*a)**2*tt+4*singleton_tt-(1+6*a-3*a*a)*m)
        regular_norm = (q-1)*rr+singleton_tt-norm
        regular_scale = root(q,True)*r+singleton_t-scale
        norm_extra, scale_extra = Row(),Row()
        for s in internal:
            bs = v(f"transverse_E8_{i}_{s}")
            norm_extra += 2*root(C[s][s]/C[i][i],True)*bs
            scale_extra += root(C[s][s],True)*bs
        ge(f"norm_{i}",regular_norm+norm_extra)
        ge(f"scale_{i}",regular_scale+scale_extra)
        if internal:
            ge(f"absolute_norm_{i}",regular_norm+4*m/C[i][i])
            ge(f"absolute_scale_{i}",regular_scale+2*m/root(C[i][i]))
        for j in range(8):
            if j==i or j in internal:
                continue
            tilt = v(f"transverse_E8_{i}_{j}")
            width = root((q-1)*(1-C[i][j]**2/(C[i][i]*C[j][j])),True)
            ge(f"direction_{i}_{j}",width*r-tilt)

    # Only the E7 attachment produces any transverse component in E8.
    # Its nonzero products form a common ray in the seven coordinates.
    i, tip = 4, 3
    amplitudes = {}
    for j in range(8):
        if j == i:
            continue
        entry = C[j][tip]-C[j][i]*C[i][tip]/C[i][i]
        amplitudes[j] = entry/root(C[j][j],True),entry/root(C[j][j])
        ge(f"long_direction_{j}",amplitudes[j][1]*(m-2*v("Y_E8_4"))-v(f"transverse_E8_4_{j}"))
    anchor = v(f"transverse_E8_4_{tip}")
    for j,(lo,hi) in amplitudes.items():
        if j != tip:
            tilt = v(f"transverse_E8_4_{j}")
            ge(f"long_ratio_low_{j}",amplitudes[tip][1]*tilt-lo*anchor)
            ge(f"long_ratio_high_{j}",hi*anchor-amplitudes[tip][0]*tilt)
    return {}, ges


def controls(fixture):
    case = fixture.example() if hasattr(fixture,"example") else fixture
    F,_,dot,_,G,vertices,rays,norms,actual = case
    bounds = thresholds()
    C = inverse(("E",8))
    q = [x for x,_ in bounds]
    counts = {}
    for idx in actual:
        S = vertices[idx]
        g = {i:{j for j in S if j!=i and G[i][j].sign()} for i in S}
        hub, = [i for i in S if len(g[i])==3]
        arms = []
        for j in g[hub]:
            path = [hub,j]
            while len(g[path[-1]])==2:
                k, = g[path[-1]]-{path[-2]}
                path.append(k)
            arms.append(path[1:])
        arms.sort(key=len,reverse=True)
        assert list(map(len,arms))==[4,2,1]
        V = [hub,*arms[0],*arms[1],*arms[2]]
        assert all(sum((G[V[i]][V[k]]*C[k][j]/2 for k in range(8)),F(0))==int(i==j)
                   for i in range(8) for j in range(8))
        exceptional = 0
        for i in range(8):
            retained = set(V)-{V[i]}
            end, = [j for j,sv in enumerate(vertices) if j!=idx and retained<=set(sv)]
            w, = set(vertices[end])-retained
            beta = [-G[old][w]/2 for old in V]
            slope = sum((C[i][j]*beta[j] for j in range(8)),F(0))
            ell2 = F(C[i][i])/(slope*slope)
            mixed = dot(rays[idx],rays[end])
            rr = norms[idx]*norms[end]/(mixed*mixed)
            tilt2 = ell2-rr
            # All E8 transverse directions are internal in this H8 control.
            phi_exact = F(Q(1,2),Q(1,2))
            assert (phi_exact*(1-rr)-1-tilt2).sign()>=0
            support = [j for j,b in enumerate(beta) if j!=i and b.sign()]
            if len(support)==1 and support[0] in bounds[i][1]:
                exceptional += 1
                b = beta[support[0]]
                assert tilt2==ell2*b*b and (4/C[i][i]-tilt2).sign()>=0
            else:
                assert tilt2.sign()>=0 and (rr*(q[i]-1)-tilt2).sign()>=0
            if i==4:
                assert support in ([],[3])
                assert tilt2==(3*rr if support else F(0))
        counts[str(idx)] = dict(axes_checked=8, internal_singleton_attachments=exceptional)

    end_checks,short_edge_checks = 0,0
    for idx,S in enumerate(vertices):
        for n in S:
            retained = set(S)-{n}
            if any(G[n][j].sign() for j in retained):
                continue
            end, = [j for j,sv in enumerate(vertices) if j!=idx and retained<=set(sv)]
            w, = set(vertices[end])-retained
            if any(G[w][j].sign() for j in retained):
                continue
            mixed = dot(rays[idx],rays[end])
            t2 = 1-norms[idx]*norms[end]/(mixed*mixed)
            for k,wall in enumerate(case[3]):
                if k in (n,w):
                    continue
                time = dot(rays[idx],wall)
                time2 = time*time/(2*norms[idx])
                b = -G[n][k]/2
                assert (t2*time2-b*b).sign()>=0
                if b.sign() or G[w][k].sign():
                    assert (4*t2*time2-(1-t2)).sign()>=0
                    short_edge_checks += 1
                end_checks += 1
    assert len(counts)>=2 and short_edge_checks
    return dict(vertex_checks=counts, perpendicular_endpoint_wall_checks=end_checks,
                short_edge_contact_checks=short_edge_checks,
                inverse_diagonal_upper_bounds=[str(v) for v in q])
