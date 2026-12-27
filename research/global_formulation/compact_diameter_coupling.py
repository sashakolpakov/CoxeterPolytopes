"""Joint observations at two diameter endpoints and in the ordinary all-vertices census."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations

from . import compact_angular_speed_bins as bins
from . import compact_wall_flow as flow
from . import conic
from .compact_nine_strict import prefix

DESCRIPTION = "research/global_formulation/compact_diameter_coupling.md"
UNIT = "face_units_0"
MARK = "diameter_mark_"


def homogeneous_marked_form(form):
    """Multiply a registered marked affine form by U, with x' = U times x."""
    return {MARK+k if k else UNIT: a for k, a in form.items()}


def coupling(marked_variables, gale_variables):
    """Build only the new arrays. Embed every marked row by homogeneous_marked_form."""
    variables, blocks, equations, labels = [], [], [], []
    signed_counts = defaultdict(dict)
    m = {}
    def var(k):
        if k in variables:
            raise ValueError(k)
        variables.append(k)
        return {k: Q(1)}
    def marked(k):
        assert k in marked_variables
        return {MARK+k: Q(1)}
    def census(k):
        assert k in gale_variables
        return {k: Q(1)}
    def ge(name, form):
        blocks.append(dict(name="diameter_bridge_"+name, entries=[[form]]))
    def eq(name, form):
        labels.append("diameter_bridge_"+name)
        equations.append(form)
    def matrix(name, a, b, c):
        blocks.append(dict(name="diameter_bridge_"+name, entries=[[a,b],[b,c]]))
    minus = lambda a: conic.times(-1, a)
    for kind, c in (("D9", 1), ("E8:1", 2)):
        pi = prefix(kind)
        m[kind] = marked(pi+"mass")
        for T, positions in flow.components(kind):
            degrees = bins.am.degrees((T[0], int(T[1:])))
            for i, j in positions:
                degree = degrees[j]
                mass, speed, square = [], [], []
                for b, (l, u) in enumerate(zip(bins.CUT[:-1], bins.CUT[1:], strict=True)):
                    tag = f"{kind.replace(':', '_')}_{i}_{b}"
                    y, t, v = (var("diameter_bin_"+tag+"_"+f) for f in ("mass", "time", "square"))
                    mass.append(y)
                    speed.append(t)
                    square.append(v)
                    matrix(tag, y, t, v)
                    ge(tag+"_left", conic.plus(t, conic.times(-l, y)))
                    ge(tag+"_right", conic.plus(conic.times(u, y), minus(t)))
                    ge(tag+"_chord", conic.plus(conic.times(l+u, t), conic.times(-l*u, y), minus(v)))
                    group = bins.label(c, degree, b, "count")
                    signed_counts[group].update(conic.times(-2, y))
                name = f"{kind.replace(':', '_')}_{i}"
                eq(name+"_mass", conic.plus(m[kind], minus(conic.plus(*mass))))
                eq(name+"_time", conic.plus(marked(pi+f"time_{i}"), minus(conic.plus(*speed))))
                eq(name+"_square", conic.plus(marked(f"time_product_{T}_{j}_{j}"), minus(conic.plus(*square))))
    for name,terms in sorted(signed_counts.items()):
        ge(name, conic.plus(census(name), terms))
    D, E = m["D9"], m["E8:1"]
    for name, mass, k in (("face_single_9_D9", D, 2), ("face_single_9_D8", D, 2),
                           ("face_single_9_E8", E, 4), ("face_single_8_D8", D, 2),
                           ("face_single_8_E8", E, 2)):
        ge(name, conic.plus(census(name), conic.times(-k, mass)))
    U = census(UNIT)
    diff = conic.plus(U, *(minus(marked(prefix(f)+"energy")) for f in m))
    b = var("diameter_reciprocal_cosine")
    d = var("diameter_cosine")
    matrix("radius_reciprocal", diff, b, U)
    matrix("radius_cosine", b, U, d)
    D8_floor, E8_floor = Q(351,70), Q(1311,70)
    total = conic.plus(census("copies_1_D9"), census("copies_2_E8"))
    rhs = conic.plus(U, d)
    ge("endpoint_height", conic.plus(total, minus(rhs), conic.times(-2*E8_floor, E)))
    ge("d8_mate_height", conic.plus(census("copies_2_D8"), conic.times(-2*D8_floor, D)))
    # The all-vertices occupation already uses its own chamber unit. Keeping
    # U=0 admits a closed relaxation; the proof objective can maximize U.
    return dict(variables=variables, blocks=blocks, equations=equations, equality_labels=labels,
                chamber_objective={UNIT: Q(1)})


def local_check(fixture):
    """Direct ordinary-census, length-cell and midpoint comparison on the actual H8 chamber."""
    sample = fixture.example()
    F, _, dot, walls, G, vertices, rays, norms, _ = sample
    z, _ = bins.ir.compact_incenter_example.center(sample)
    delta = -dot(z,z)
    H2 = [dot(z,p)*dot(z,p)/w for p,w in zip(rays,norms,strict=True)]
    d2 = F(0)
    for p,q in combinations(range(len(rays)), 2):
        g = dot(rays[p],rays[q])
        value = g*g/(norms[p]*norms[q])
        if (value-d2).sign() > 0:
            pair = p,q
            d2 = value
    p,q = pair
    value = (H2[p]+H2[q])/delta-1
    assert value.sign() > 0 and (value*value-d2).sign() >= 0
    ends = defaultdict(list)
    for p,I in enumerate(vertices):
        for j in I:
            ends[frozenset(I)-{j}].append((p,j))
    allowed = set(T for group in bins.am.scope(8,False).values() for T in group)
    classes = [bins.am.match_components(I,G,allowed) for I in vertices]
    ordinary, selected = Counter(), Counter()
    for edge in ends.values():
        (s,i),(r,j) = edge
        g = dot(rays[s],rays[r])
        t2 = 1-norms[s]*norms[r]/(g*g)
        b = next(k for k in range(6) if (t2-bins.CUT[k+1]**2).sign() < 0)
        assert (t2-bins.CUT[b]**2).sign() >= 0
        for s,i in edge:
            c = len(classes[s])
            T,order = next((T,order) for T,order in classes[s] if i in order)
            a = bins.am.degrees(T)[order.index(i)]
            ordinary[c,a,b] += 1
            if s in pair:
                selected[c,a,b] += 1
    assert sum(selected.values()) == 16 and all(ordinary[k] >= m for k,m in selected.items())
    return dict(diameter_endpoints=list(pair), squared_cosh_diameter=d2.encoded(),
                checked_oriented_ends=sum(ordinary.values()), selected_oriented_ends=16)
