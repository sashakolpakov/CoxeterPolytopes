"""Three simultaneous edge endpoints and their compulsory two-face vertex in H9."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from .compact_diameter_pair import TYPES
from .compact_distances import root
from .compact_transverse_neighbour_cut import BONDS, moments


NOTE = "research/global_formulation/compact_mixed_singleton_owners.md"
EPS = Q(1, 10**10)
R = Q(1, 10000)
A, T = (1 + R) / 2, (1 - R) / 2
H1, H3, SINGLE = Q(66, 601), Q(132, 601), Q(367, 601)
O = tuple(Q(n, 97) for n in (47, 60, 60))
D6 = tuple(T * (H1 * u + H3 * v) for u, v in
           zip((2, 4, 4, 4, 2, 2), (2, 4, 6, 8, 4, 4), strict=True))


def squares():
    for k, value in (("a", A), ("b", A), (1, R)):
        yield EPS, {k: 1, 0: -value}
    for tag in ("x", "y"):
        for k, value in enumerate(D6):
            yield EPS, {f"{tag}{k}": 1, 0: -value}
        yield EPS, {0: -T * SINGLE, **{f"{tag}{k}": value for k, value in enumerate(O, 6)}}
    for i, j in combinations(range(9), 2):
        yield Q(1, 10), {0: -Q(int((i, j) in BONDS), 2), f"c{i}_{j}": 1}


def build(parent):
    available = set(parent["variables"])
    blocks = []
    for types in combinations_with_replacement(TYPES, 2):
        coord = moments(types)
        out = defaultdict(Q, {coord(0, 0): -1})
        for radius, form in squares():
            for i, vi in form.items():
                for j, vj in form.items():
                    out[coord(i, j)] += Q(vi * vj) / radius**2
        row = {k: v for k, v in out.items() if v}
        assert row.keys() <= available
        tag = "_".join(types).replace(":", "_")
        blocks.append(dict(name=f"mixed_singleton_owners_{tag}_second_vertex", entries=[[row]]))
    return blocks


def control():
    """Outward interval bounds valid on the entire strict sublevel set B<1."""
    am, ap, rm, rp = A - EPS, A + EPS, R - EPS, R + EPS
    z = [2 * v for v in D6]
    gram_z = [z[k] - sum((z[j] / 2 for j in range(6) if tuple(sorted((j, k))) in BONDS), Q(0))
              for k in range(6)]
    assert gram_z == [0, 2*T*H1, 0, 2*T*H3, 0, 0]
    assert sum(v*v for v in O) == 1
    energy = sum(u*v for u, v in zip(z, gram_z, strict=True))
    assert energy == 4*T*T*(1-SINGLE**2)
    lm, lp = 2*T*SINGLE - 2*EPS, 2*T*SINGLE + 2*EPS
    H = (2*ap)**2 - 2*rm**2 - 2*rm - energy + 4*EPS*sum(map(abs, gram_z)) - lm**2
    J = (2*EPS)**2 + 2*rp - 2*rm**2
    assert 0 < H < Q(201, 10**6) and 0 < J < Q(201, 10**6)
    glo = [Q(281,1000), Q(363,1000), Q(363,1000)]
    cap = [Q(57,100), Q(677,1000), Q(677,1000)]
    sinh = [Q(7,10), Q(925,1000), Q(925,1000)]
    assert all((x-EPS)/ap > Q(65,100) for x in D6)
    constant = 2*am**2 - 2*rp*ap**2 - (1+rp)*J/2
    quadratic = (1-rp)/2
    ranges, controls = [], []
    for i, oi in enumerate(O):
        radius = root((1-oi**2)*H, True)
        lo, hi = lm*oi-radius, lp*oi+radius
        ranges.append((lo, hi))
        assert 0 < lo < hi and lo/(2*ap) > glo[i]
        assert constant > quadratic*hi**2
        umax = 2*ap*hi/(constant + quadratic*hi**2)
        assert umax < cap[i] and cap[i]**2 < sinh[i]**2/(1+sinh[i]**2)
        controls.append(dict(axis=i+6, sum_coordinate_interval=(lo,hi),
                             combined_endpoint_height_lower=glo[i], cap=umax,
                             coarse_cap=cap[i], sinh_upper=sinh[i]))
    for i, j in combinations(range(3),2):
        assert glo[i]/cap[i] + glo[j]/cap[j] > 1
        assert sinh[i]*sinh[j] < 1
    for i in range(3):
        remaining = sinh[i]*(1-glo[i]/cap[i])
        thresholds = (Q(65,200), sum(glo[j]/2 for j in range(3) if i!=j))
        assert all(remaining**2/2 < threshold**2 for threshold in thresholds)
    assert max(cap)**2 < Q(1,2) and max(sinh)**2-Q(1,2)<Q(1,2)
    assert sinh[0]**2*Q(3,4) < 1/(4*cap[1]**2)
    assert sinh[1]**2*Q(3,4) < 1/(4*cap[0]**2)
    assert (sinh[0]*sinh[1])**2 < Q(1,2)
    assert Q(103,25)**2 < 17
    assert (1+Q(103,25))/(7+Q(103,25)) > cap[1]**2
    assert sinh[0]**2 < Q(1,2)
    tau = Q(6435,10000)
    assert (1+tau**2)**2 < 2
    lo, hi = ranges[1][0]+ranges[2][0], ranges[1][1]+ranges[2][1]
    diag_quadratic = 4*am**2 - 4*rp*ap**2 + (1-rp)*lo**2/2 - (1+rp)*J
    margin = tau*diag_quadratic - 2*ap*hi
    assert diag_quadratic > 0 and margin > 0
    return dict(epsilon=EPS, residual_sum_norm_squared_upper=H, difference_norm_squared_upper=J,
                axes=controls, compulsory_diagonal_scaled_margin_lower=margin,
                compulsory_diagonal_tanh_lower=tau)
