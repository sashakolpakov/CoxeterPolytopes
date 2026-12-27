"""Degree-five moment support for actual half-edge tangents at the surviving frames."""

from fractions import Fraction as Q

from . import compact_d9_opening_rows as d9, compact_wall_flow as flow, conic
from .compact_conditional_moments import mixed
from .compact_distances import Model, Row, root
from .compact_nine_sectional import D4_INVERSE, DROP
from .compact_nine_traces import trace_forms

DESCRIPTION = "research/global_formulation/compact_half_edge_support.md"
HEIGHT = Q(21, 50)
GRID = 10**6


def half(t, upper=False):
    return t/(1+root(1-t*t, not upper))


def projection_cap(alpha, budget):
    """Max of the scalar product with a unit dual of squared normal projection alpha."""
    if alpha <= budget:
        return Q(1)
    return min(Q(1), root(alpha*budget,True)+root((1-alpha)*(1-budget),True))


def e8_time(C, i):
    # This is the direction-specific tube through the complete E8 component.
    floor = (3+root(5))/2
    values = []
    for j in range(8):
        rem = (C[j][j]-C[j][i]**2/C[i][i])/2
        charge = max(floor, C[j][j]/2)
        values.append(Q(1) if rem >= 1 else (charge-1)/(charge-rem))
    return root(min(values))


def support():
    _, _, matrices = trace_forms()
    out = {}
    T1 = root(Q(79,128), True)
    for frame, C in matrices.items():
        for kind, axes in flow.components(frame):
            for i,j in axes:
                lower,upper = Q(0), projection_cap(1/C[i][i], HEIGHT*HEIGHT)
                if i in DROP[frame]:
                    pos = DROP[frame].index(i)
                    removed = Q(D4_INVERSE[pos][pos])/C[i][i]
                    cap = Q(11 if frame=="D9" else 9, 100)
                    upper = min(upper, projection_cap(removed, cap))
                if frame == "D9":
                    if i == 0:
                        lower = half(root(Q(1,2))/d9.T2_MAX)
                        upper = min(upper, half(T1,True))
                    else:
                        angle = C[0][i]/root(C[0][0]*C[i][i],True)
                        lower = half(angle/T1)
                        if i == 1:
                            upper = min(upper, d9.X2_MAX)
                elif kind == "E8":
                    lower = half(e8_time(C, i))
                else:
                    assert kind == "A1" and i == 8
                    upper = min(upper, HEIGHT)
                lo = Q(lower*GRID//1, GRID)
                hi = -Q(-upper*GRID//1, GRID)
                assert 0 <= lo < hi <= 1 and (lo or hi < 1)
                out[kind,j] = (lo,hi)
    assert len(out) == 18 and out["A1",0] == (0,HEIGHT)
    return out


def power_moments(m, w, t, y, tt, third):
    # The six moments are represented by exact existing scientific coordinates.
    s2 = tt/4
    return [m-y-s2, t/2-third, s2, third, y-s2, w-t/2-third]


def forms(parent):
    variables = set(parent["variables"])
    rows, blocks = {}, []
    intervals = support()
    occurrences = Model(9)
    for kind,i in intervals:
        occurrences.var(f"T_{kind}_{i}")
        for j in range(i, int(kind[1:])):
            occurrences.var(f"time_product_{kind}_{i}_{j}")
    for (kind,j),(lo,hi) in sorted(intervals.items()):
        key = f"{kind}_{j}"
        def v(name):
            assert name in variables, name
            return Row({name: Q(1)})
        m, w, t, y, tt, a = [v(name) for name in ("N_"+kind, "W_"+key, "T_"+key,
                                                 "Y_"+key, f"time_product_{key}_{j}", "angle_third_"+key)]
        s = power_moments(m,w,t,y,tt,a)
        # Include the obvious linear contractions with positive weight. They
        # also explicitly expose the diagonal support bound in the old [0,1]
        # single-denominator coordinates.
        name = "half_support_"+key
        rows[name+"_mass_low"] = dict(w-lo*m)
        rows[name+"_mass_high"] = dict(hi*m-w)
        rows[name+"_cubic_low"] = dict(w-t/2-lo*y)
        rows[name+"_cubic_high"] = dict(hi*y-w+t/2)
        for side, offset, sign in (("low",lo,1), ("high",hi,-1)):
            entries = [[dict(sign*(s[i+j+1]-offset*s[i+j])) for j in range(3)] for i in range(3)]
            blocks.append(dict(name=name+"_"+side,entries=entries))
        for other in range(int(kind[1:])):
            if other == j:
                continue
            u = mixed(occurrences,kind,j,other)
            low_w, high_w = intervals[kind,other]
            low_t, high_t = (2*w/(1+w*w) for w in (low_w,high_w))
            for side, coef, sign in (("low",low_t,1),("high",high_t,-1)):
                edge = f"{name}_with_{other}_{side}"
                z = [sign*(a-coef*b) for a,b in zip(u,s[:5],strict=True)]
                blocks.append(dict(name=edge, entries=[[dict(z[a+b]) for b in range(3)] for a in range(3)]))
                cut = [-z[k+2]+(lo+hi)*z[k+1]-lo*hi*z[k] for k in range(3)]
                blocks.append(dict(name=edge+"_interval",entries=[[dict(cut[a+b]) for b in range(2)]
                                                                   for a in range(2)]))
    assert set(occurrences.V) <= variables
    return {}, rows, blocks


def controls(fixture):
    """Check the polynomial reconstruction and actual H8 normalized axes without radicals."""
    # Clearing (1+w^2)^2 gives degree at most five. Six distinct rational w
    # therefore check these polynomial identities on all real lengths.
    for v in map(Q, ("0","1/9","1/6","2/7","3/4","1")):
        den = 1+v*v
        t = 2*v/den
        s = power_moments(Q(1), v, t, v*v/den, t*t, v**3/(den*den))
        assert s == [v**k/(den*den) for k in range(6)]
        for a,sgn in ((Q(1,8),1),(Q(7,8),-1)):
            assert all(sgn*(s[i+j+1]-a*s[i+j]) == sgn*(v-a)*v**i*v**j/(den*den)
                       for i in range(3) for j in range(3))
    # Check the mixed-coordinate reconstruction using asymmetric rational
    # arguments and endpoint weights. In w the cleared degree is at most four.
    test_model = Model(9)
    test_model.var("T_E8_1")
    test_model.var("time_product_E8_0_1")
    oriented = mixed(test_model,"E8",0,1)
    mixed_tests = 0
    for v in map(Q, ("0","1/9","1/4","3/4","1")):
        for neighbour in (Q(1,7),Q(2,3)):
            den, speed = 1+v*v, 2*neighbour/(1+neighbour*neighbour)
            u = [speed*v**k/(den*den) for k in range(5)]
            values = {"T_E8_1":speed,"time_product_E8_0_1":2*v*speed/den}
            values.update({f"neighbour_E8_0_1_{k}":u[k] for k in range(3)})
            assert [conic.value(x,values) for x in oriented] == u
            for l,h in [(Q(0),Q(1)),(v,Q(1))]:
                for a,sgn in ((Q(0),1),(Q(1),-1)):
                    z = [sgn*(u[k]-a*v**k/(den*den)) for k in range(5)]
                    assert all(-z[k+2]+(l+h)*z[k+1]-l*h*z[k] ==
                               sgn*(speed-a)*(v-l)*(h-v)*v**k/(den*den) for k in range(3))
            mixed_tests += 1
    field, _, dot, walls, G, vertices, rays, norms, actual = fixture.example()
    tested = {}
    for p, (_, z, _, weight) in actual.items():
        old = vertices[p]
        C = fixture.inverse([[G[i][j]/2 for j in old] for i in old], field)
        assert sorted(c.a for i in range(8) for c in [C[i][i]] if c.b==0) == [4,8,12,16,24,28,40,60]
        rational = [[a.a for a in row] for row in C]
        assert all(a.b == 0 for row in C for a in row)
        measured = []
        for i,wall in enumerate(old):
            retained = set(old)-{wall}
            neighbour, = [a for a,I in enumerate(vertices) if a!=p and retained<=set(I)]
            product = dot(rays[p],rays[neighbour])
            t2 = 1-norms[p]*norms[neighbour]/(product*product)
            lower = e8_time(rational,i)
            assert (t2-lower*lower).sign() >= 0
            # A dyadic interval on the measured half-length is computed by
            # comparing squared edge tangents, all in the stored exact field.
            l,u = 0, 1<<22
            while u-l>1:
                mid = (l+u)//2
                w = Q(mid,1<<22)
                if (t2-(2*w/(1+w*w))**2).sign() >= 0:
                    l = mid
                else:
                    u = mid
            assert l < u
            a,b = Q(l,1<<22),Q(u,1<<22)
            low_t,high_t = 2*a/(1+a*a),2*b/(1+b*b)
            measured.append((t2,low_t,high_t))
            f = [dot(z,walls[k]) for k in old]
            x = sum(a*b for a,b in zip(C[i],f,strict=True))
            x2 = x*x*norms[p]/(2*C[i][i]*weight*weight)
            assert (1-x2).sign() >= 0 and (4*x2-t2*(1+x2)*(1+x2)).sign() >= 0
            # Actual H8 cap is one. The H9 21/50 cap is a separate audited input.
            assert (x2-Q(l,1<<22)**2).sign() >= 0
        pairs = 0
        for i,(t2,a,b) in enumerate(measured):
            for j,(v2,l,h) in enumerate(measured):
                if i == j:
                    continue
                # The two PSD integrands have weights T_j-l or h-T_j,
                # multiplied by 1 or (w_i-a_i)(b_i-w_i). The sign of
                # each factor at the actual edge is exact by monotonicity.
                assert (t2-a*a).sign() >= 0 and (b*b-t2).sign() >= 0
                assert (v2-l*l).sign() >= 0 and (h*h-v2).sign() >= 0
                pairs += 1
        assert pairs == 56
        tested[p] = dict(actual_edges=8, directional_tubes=8, normalized_farthest_comparisons=8,
                         actual_ordered_pair_weights=pairs)
    assert len(tested)>=2
    return dict(polynomial_identity_nodes=6, mixed_identity_controls=mixed_tests, actual_h8=tested, interval_grid=GRID,
                h9_intervals={f"{k}_{j}":[str(a),str(b)] for (k,j),(a,b) in support().items()})
