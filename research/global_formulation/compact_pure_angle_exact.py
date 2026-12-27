"""Exact pure-wall contact equations in the original two-step stem tables."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from . import conic
from .compact_joint_angles import PAIRS, multiply


def rational_root(q):
    a, b = isqrt(q.numerator), isqrt(q.denominator)
    return Q(a, b) if a*a == q.numerator and b*b == q.denominator else None


def cosine(label):
    """cos(pi/m) = constant + coefficient * sqrt(radicand)."""
    return {2: (Q(0), Q(0), Q(1)), 3: (Q(1, 2), Q(0), Q(1)),
            4: (Q(0), Q(1), Q(1, 2)), 5: (Q(1, 4), Q(1, 4), Q(5)),
            6: (Q(0), Q(1), Q(3, 4))}[label]


def tables():
    for kind, length in (("B9", 9), ("D9", 7)):
        for i in range(length-2):
            j = i + 2
            q = Q(i+1, j+1)
            for label in range(2, 7):
                yield f"law_{kind}_{i}_{j}_{label}", q, label


def weighted_forms(prefix, a, b):
    """Integral of w, wX, wZ on the finite class, using the circle relation."""
    def moment(c, d):
        return {f"{prefix}_{i}_{j}": Q(x*y)
                for i, x in multiply(a, c) for j, y in multiply(b, d)}
    return moment(0, 0), moment(1, 1), moment(2, 2)


def affine_identity(prefix, q, label):
    """Return the rational table identity and the ratio gamma/K if applicable."""
    c, h, g = cosine(label)
    mass = {prefix+"_0_0": Q(1)}
    xx = {prefix+"_3_3": Q(1)}
    xz = {prefix+"_4_4": Q(1)}
    zz = conic.plus(mass, {prefix+"_3_0": -1, prefix+"_0_3": -1}, xx)
    head = conic.plus(xx, conic.times(-q, mass))
    if not h:
        return conic.plus(head, conic.times(-2*c, xz), conic.times(c*c, zz)), None
    kgamma = rational_root(q*g) if not c else None
    if kgamma is not None:
        z = {prefix+"_2_2": Q(1)}
        return conic.plus(head, conic.times(-2*kgamma, z), conic.times(-g, zz)), kgamma/q
    return None, None


def pencils(q, u, v):
    """Two rational symmetric cones for u=sqrt(q)*v, v nonnegative."""
    return ([[conic.times(q, v), u], [u, v]],
            [[u, conic.times(q, v)], [conic.times(q, v), conic.times(q, u)]])


def sign(x):
    return (x > 0) - (x < 0)


def single_sign(a, b, q):
    """Sign of a+b sqrt(q) over Q, including cancellations."""
    if not b or not q:
        return sign(a)
    if not a or sign(a) == sign(b):
        return sign(b)
    return sign(a)*sign(a*a-b*b*q)


def two_sign(a, b, q, c, g):
    """Sign of a+b sqrt(q)+c sqrt(g) in the positive real embedding."""
    left = single_sign(a, b, q)
    if not c or not g:
        return left
    if not left or left == sign(c):
        return sign(c)
    return left*single_sign(a*a+b*b*q-c*c*g, 2*a*b, q)


def root_interval(q, bits):
    den = 2**bits
    num = isqrt((q.numerator*den*den)//q.denominator)
    lo = Q(num, den)
    hi = lo if lo*lo == q else Q(num+1, den)
    assert lo*lo <= q <= hi*hi
    return lo, hi


def rational_separator(q, label, forms, values, residual_sign):
    """Return a geometrically valid rational halfspace missed by the point."""
    m, x, z = forms
    vm, vx, vz = values
    c, h, g = cosine(label)
    bits = 8
    while bits <= 8192:
        # For actual observations m=E[w], z=E[wZ] are both nonnegative.
        k = root_interval(q, bits)[residual_sign > 0]
        gamma = c + h*root_interval(g, bits)[residual_sign > 0]
        price = -residual_sign*(vx-k*vm-gamma*vz)
        if price < 0:
            row = conic.times(-residual_sign, conic.plus(
                x, conic.times(-k, m), conic.times(-gamma, z)))
            return dict(row=row, slack=price, bits=bits)
        bits *= 2
    raise ValueError("Could not separate a nonzero exact residual within 8192 dyadic bits")


def controls():
    """An asymmetric rational circle atom checks every moment index and both pencil maps."""
    from .compact_joint_angles import times
    from .compact_distances import correlations

    a, b = (times(w) for w in (Q(1, 3), Q(2, 3)))
    left, right = ([*y, y[1]**2, y[1]*y[2]] for y in (a, b))
    x, z = a[1]*b[1], a[2]*b[2]
    states = affine = weights = 0
    for prefix, q, label in tables():
        _, kind, i, j, _ = prefix.split("_")
        lo, hi = correlations((kind[0], 9))
        assert lo[int(i)][int(j)]**2 < q < hi[int(i)][int(j)]**2
        point = {f"{prefix}_{s}_{t}": left[s]*right[t] for s,t in product(range(5),repeat=2)}
        eq, ratio = affine_identity(prefix, q, label)
        c, h, g = cosine(label)
        if eq is not None:
            expected = (x-c*z)**2-q if ratio is None else x*x-q-2*q*ratio*z-g*z*z
            assert conic.value(eq, point) == expected
            assert rational_root(q) is None
            if ratio is not None:
                assert q*ratio**2 == g
            affine += 1
        for s, t in PAIRS:
            forms = weighted_forms(prefix, s, t)
            values = tuple(conic.value(f, point) for f in forms)
            w = a[s]*b[t]
            assert values == (w, w*x, w*z)
            sg = two_sign(values[1]-c*values[2], -values[0],q,-h*values[2],g)
            if sg:
                cut = rational_separator(q,label,forms,values,sg)
                assert conic.value(cut["row"],point) == cut["slack"] < 0
            weights += 1
        states += 1
    assert states == 60 and affine == 29 and weights == 540
    # Equal and opposite radicals, exact zero, shared and distinct fields.
    assert two_sign(Q(0),Q(1),Q(2),Q(-2),Q(1,2)) == 0
    assert two_sign(Q(2),Q(-1),Q(2),Q(-1),Q(2)) == -1
    assert two_sign(Q(-2),Q(1),Q(2),Q(1),Q(3)) == 1
    return dict(states=states, rational_norm_rows=affine, weighted_contact_tests=weights)
