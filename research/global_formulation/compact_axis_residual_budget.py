"""Original-coordinate transverse budgets using the wall normalization at every axis."""
from fractions import Fraction as Q
from math import isqrt

from . import data
from .compact_distances import inverse


TYPES = (("D", 9), ("E", 8))
SINGLETON_SQUARE = "time_product_A1_0_0"
GRID = 1 << 20


def upper_root(q):
    floor = isqrt(q.numerator*GRID*GRID//q.denominator)
    value = Q(floor, GRID)
    if value*value < q:
        value += Q(1, GRID)
    assert (value-Q(1,GRID))**2 < q <= value*value
    return value


def diagram_metric(kind, n):
    C = inverse((kind,n))
    diagram = data.graph(kind,n)
    gram = [[Q(i == j) - (Q(1,2) if j in diagram[i] else 0) for j in range(n)] for i in range(n)]
    assert all(sum(gram[i][k]*C[k][j] for k in range(n)) == int(i == j) for i in range(n) for j in range(n))
    assert all(v > 0 for row in C for v in row)
    return C


def row_data():
    for kind,n in TYPES:
        C = diagram_metric(kind,n)
        label = kind+str(n)
        for i in range(n):
            row = {f"normal_product_{label}_{i}_{i}": Q(-1)}
            if label == "E8":
                row[SINGLETON_SQUARE] = Q(1)
            retained = {}
            for j in range(n):
                if i == j:
                    continue
                d = C[j][j]-C[i][j]**2/C[i][i]
                assert d > 0
                ratio_sq = C[j][j]*C[i][i]/C[i][j]**2
                upper = upper_root(ratio_sq)
                retained[j] = dict(inverse_retained_diagonal=d, reciprocal_cosine_square=ratio_sq,
                                   upper_coefficient=upper, possible_contact=d<4)
                if d < 4:
                    row[f"transverse_{label}_{i}_{j}"] = upper
            yield f"axis_residual_budget_{label}_{i}", row, retained


def rational_controls():
    """Unit-normal controls on each allowed retained column, including pure and singleton-only residuals."""
    count = pure = with_singleton = omitted = 0
    for kind,n in TYPES:
        C = diagram_metric(kind,n)
        for i in range(n):
            D = [[C[j][k]-C[j][i]*C[i][k]/C[i][i] for k in range(n)] for j in range(n)]
            for active in [None]+[k for k in range(n) if k!=i]:
                if active is not None and D[active][active]>=4:
                    omitted += 1
                    continue
                beta = [Q(0)]*n
                beta[i] = Q(3,2)
                if active is not None:
                    beta[active] = Q(1,2)
                P = sum(C[i][j]*beta[j] for j in range(n))
                A2 = P*P/C[i][i]
                ell2 = 1/A2
                u = [sum(D[j][k]*beta[k] for k in range(n)) for j in range(n)]
                B = sum(x*y for x,y in zip(beta,u))
                ratios = [C[i][i]*u[j]/(P*C[i][j]) for j in range(n)]
                lam = [C[i][j]*beta[j]/P for j in range(n)]
                assert sum(lam)==1 and min(lam+ratios)>=0 and B<1
                assert sum(l*r for l,r in zip(lam,ratios)) == B*ell2
                envelope = sum(ratios[j] for j in range(n) if j!=i and D[j][j]<4)
                singleton_powers = [Q(0)]
                if kind=="E" and B+Q(1,4)<1:
                    singleton_powers.append(Q(1,4))
                for b2 in singleton_powers:
                    h2 = (1-B-b2)*ell2
                    t2 = 1-h2
                    R2 = ell2-h2
                    assert 0<h2<1 and R2==(B+b2)*ell2
                    s2 = Q(0)
                    if kind=="E":
                        # Place the perpendicular foot at the incident end when
                        # b=0, and at the remote end when b'=0.
                        s2 = b2/(A2*t2) if b2 else Q(1,4)/(A2*t2+Q(1,4))
                    assert 0<=s2<1 and R2<=envelope+s2
                    if b2:
                        assert s2*t2 == ell2*b2
                        with_singleton += 1
                    if not R2:
                        pure += 1
                    count += 1
    assert pure==17 and with_singleton>=8 and omitted>0
    return dict(synthetic_opening_normal_checks=count,zero_residual_cases=pure,
                nonzero_singleton_residual_cases=with_singleton,
                ruled_out_retained_simple_bonds=omitted)


def h8_control(fixture):
    """Both sides and the unrounded weighted identity in the original facet field."""
    from .compact_angular_model import match_components

    F,_,dot,_,G,vertices,rays,norms,actual = fixture.example()
    C = diagram_metric("E",8)
    controls = []
    for p in actual:
        (_,ids), = match_components(vertices[p],G,[("E",8)])
        assert all(sum(G[ids[i]][ids[k]]*C[k][j]/2 for k in range(8)) == int(i==j)
                   for i in range(8) for j in range(8))
        for i in range(8):
            keep = set(ids)-{ids[i]}
            other, = (j for j,vs in enumerate(vertices) if j!=p and keep.issubset(vs))
            wall, = set(vertices[other])-keep
            beta = [-G[a][wall]/2 for a in ids]
            slope = sum((C[i][j]*beta[j] for j in range(8)),F(0))
            assert slope.sign()>0 and all(v.sign()>=0 for v in beta)
            ell2 = F(C[i][i])/(slope*slope)
            dotpq = dot(rays[p],rays[other])
            h2 = norms[p]*norms[other]/(dotpq*dotpq)
            real_residual = ell2-h2
            exact_weighted = F(0)
            budget = F(0)
            weights = []
            for j in range(8):
                lam = C[i][j]*beta[j]/slope
                weights.append(lam)
                if i == j:
                    continue
                d = [C[j][k]-C[j][i]*C[i][k]/C[i][i] for k in range(8)]
                projection = sum((d[k]*b for k,b in enumerate(beta)),F(0))
                ratio = C[i][i]*projection/(slope*C[i][j])
                assert ratio.sign()>=0
                exact_weighted += lam*ratio
                if d[j]>=4:
                    assert not beta[j].sign()
                else:
                    budget += ratio
            assert sum(weights,F(0)) == 1 and all(w.sign()>=0 for w in weights)
            assert exact_weighted == real_residual and (budget-real_residual).sign()>=0
            controls.append(dict(vertex=p,axis=i,other_vertex=other,physical_wall=wall,
                                 residual_square=real_residual.encoded(),unrounded_slack=(budget-real_residual).encoded()))
    assert len(controls)>=16
    return controls
