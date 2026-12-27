"""Pure pair support and three exceptional tip bounds in the parent variables."""
from fractions import Fraction as Q

from . import compact_conditional_moments as half
from .compact_axis_residual_budget import diagram_metric
from .compact_distances import Row, root
from .compact_wall_flow import components


def build(variables):
    class Existing:
        V = {k: Row({k: Q(1)}) for k in variables}

        def var(self, key):
            return self.V[key]

    p = Existing()
    v = p.var
    equations, blocks = {}, []

    def eq(name, f):
        equations["pure9_" + name] = dict(f)

    def ge(name, f):
        blocks.append(dict(name="pure9_" + name, entries=[[dict(f)]]))

    md, me = v("N_D9"), v("N_E8")
    eq("finite", v("flow_D9_wall_6_0_mass"))
    for j in range(5):
        eq(f"tilt_{j}", v(f"law_D9_1_3_left_{j}_0"))
    eq("normal", v("normal_product_D9_1_1"))
    eq("distance", v("Z_D9_1")-v("T_D9_1"))
    eq("scale", v("wall_scale_D9_1")+2*v("Y_D9_1")-md)
    lo, hi = root(Q(1,2)), root(Q(1,2), True)
    assert lo**2 < Q(1,2) < hi**2
    for i, j in ((0,1),(1,0)):
        y = half.sequence(p, "D9", i)
        u = half.mixed(p, "D9", i, j)
        for r in range(4):
            weight = y[r]+y[r+2]
            ge(f"moment_{i}_{r}_lo", 2*u[r+1]-lo*weight)
            ge(f"moment_{i}_{r}_hi", hi*weight-2*u[r+1])
    x, y = (v(f"time_product_D9_{i}_{i}") for i in range(2))
    a2, b2 = Q(64,79), Q(15,16)
    assert 1264*a2*b2 == 960 and 1264*(a2+b2) == 2209
    ge("secant", 2209*md-1920*x-1264*y)
    a, b = root(a2), root(b2, True)
    z = root(2)
    eps = Q(1,10**12)
    assert 0 < a < b < 1 and a*a <= a2 and b*b >= b2 and z*z < 2 < (z+eps)**2
    m = [2*x, z*v("T_D9_0"), md, v("T_D9_1"), y]
    local = [(a+b)*m[k+1]-a*b*m[k]-m[k+2] for k in range(3)]
    # Diagonal compensation covers the only irrational coefficient in m.
    support = [[dict(local[i+j] + (3*eps*md if i==j else Row())) for j in range(2)] for i in range(2)]

    tag = "flow_E8_1_wall_"
    A, B, C = (v(tag+k+"_mass") for k in ("1_0","3_0","1_1"))
    speeds = (Q(1,13), Q(1,49), Q(4,625))
    for name, fn in (
        ("T_A1_0", lambda q: root(q)),
        ("time_product_A1_0_0", lambda q: q),
        ("W_A1_0", lambda q: root(q)/(1+root(1-q, True))),
        ("Y_A1_0", lambda q: (1-root(1-q, True))/2),
    ):
        ge("speed_"+name, v(name)-sum(fn(q)*f for q,f in zip(speeds,(A,B,C),strict=True)))

    slots = {i:k for k,i in dict(components("E8:1"))["E8"]}
    assert [slots[i] for i in (4,6,7)] == [0,6,7]
    def square(i):
        return me-v(f"time_product_E8_{i}_{i}")+v(f"normal_product_E8_{i}_{i}")

    def tilt(i, j):
        return v(f"transverse_E8_{i}_{j}")

    H = tilt(4,3)
    scale = v("wall_scale_E8_4")
    ge("long_upper", Q(".309")*me-square(4)-Q("1.28")*H-Q(".059")*C)
    ge("long_lower", scale+Q("1.733")*H-(A+B)/2)
    ge("long_first", scale-Q("2.309")*H-A/2)
    ge("long_square", square(4)+Q("1.361")*H-(A+B)/4)
    assert Q("1.733")**2>3 and 3*Q("2.309")**2<16
    assert Q("1.361")**2 > Q(11**2*3,14**2)
    assert Q(4,49)+Q("1.28")*Q("1.733")/14 < Q(1,4)
    prices = [
        (6, "middle", Q(".191"), {5:Q("1.55")}, Q(".058")),
        (6, "middle_cross", Q(".191"), {7:Q(1)}, Q(0)),
        (7, "short", Q(".0955"), {4:Q(".11"), 6:Q(".19")}, Q(".033")),
    ]
    G = diagram_metric("E",8)
    c4, c5 = root(Q(1,2)), (1+root(5))/4
    controls = {}
    for i, name, cap, costs, dot in prices:
        dotted = v(tag+str(1 << slots[i])+"_1_mass")
        ge(name, cap*me-square(i)-sum(w*tilt(i,k) for k,w in costs.items())-dot*dotted)
        d = G[i][i]
        assert d == {6:8,7:16}[i]
        def residual(j,k):
            return G[j][k]-G[i][j]*G[i][k]/d
        # All single attachments allowed by positive definiteness.
        choices = [(None,Q(0),Q(0),c5)]
        for j in range(8):
            if j == i:
                continue
            if residual(j,j) < 4:
                choices.append((j,Q(1,2),Q(1,2),c4))
            if residual(j,j) < 2:
                assert i == 7 and j in (4,6) and residual(j,j)==Q(7,4)
                assert c5**2*residual(j,j)>1
                choices.append((j,c4,hi,c4 if j==4 else Q(1,2)))
        tests = []
        for j, low, high, gamma in choices:
            for disjoint in (False,True):
                g = 1 if disjoint else gamma
                length = root(d,True)/(d*g + (G[i][j]*low if j is not None else 0))
                loss = length**2
                if j is not None:
                    loss += length*high*sum(w*residual(j,k)/root(G[k][k]) for k,w in costs.items())
                slack = cap-loss-(dot if disjoint else Q(0))
                assert slack>=0,(name,j,low,g,float(slack))
                tests.append(dict(j=j,contact_lower=low,dotted=disjoint,slack=slack))
        controls[name] = tests
    blocks.append(dict(name="pure9_pair_support", entries=support))
    return equations, blocks, dict(tip_controls=controls, support_interval=[a,b],
                                   speed_squares=speeds, root_error=eps)
