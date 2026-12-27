"""Fixed points on all incident edges at both ends of a selected diameter."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt

from . import compact_diameter_pair as pair
from . import compact_half_edge_support as edge
from .compact_nine_traces import trace_forms
from .compact_wall_flow import components

NOTE = "research/global_formulation/compact_opposite_edge_probes.md"
GRID = 10**6


def probe(diagonal, floor):
    """Largest grid k with sqrt(diagonal) k <= the certified half-tangent floor."""
    scaled = floor * floor * GRID**2 / diagonal
    k = Q(isqrt(scaled.numerator // scaled.denominator), GRID)
    assert diagonal*k*k <= floor*floor < diagonal*(k+Q(1, GRID))**2
    e = diagonal*k*k
    c, s = (1+e)/(1-e), 2*k/(1-e)
    assert 0 <= e < 1 and c*c-diagonal*s*s == 1
    return k, c, s


def fixed_probes():
    intervals = edge.support()
    matrices = trace_forms()[2]
    result = {}
    for frame in pair.TYPES:
        C = matrices[frame]
        axes = {}
        for kind, directions in components(frame):
            for i, j in directions:
                lower = intervals[kind, j][0]
                if kind == "A1":
                    # Two E8 rays force tanh L > 1/26 at this endpoint.
                    assert frame == "E8:1" and (i,j) == (8,0) and C[i][i] == 1
                    assert 2*(2*Q(6,7)-1)**2 > 1
                    lower = max(lower,Q(1,52))
                k, c, s = probe(C[i][i], lower)
                assert k > 0
                axes[i] = dict(axis=i, kind=kind, component_axis=j, floor=lower, k=k, c=c, s=s)
        assert set(axes) == set(range(9))
        result[frame] = [axes[i] for i in range(9)]
    return matrices, result


def distance_forms(C, D, left_probes, right_probes):
    """Coefficient vectors for -r P_i.Q_j in the scientific cell's raw observation order."""
    n = len(C)
    assert len(D) == len(left_probes) == len(right_probes) == n
    forms = {}
    for i, j in product(range(n), repeat=2):
        c, s = left_probes[i]["c"], left_probes[i]["s"]
        h, v = right_probes[j]["c"], right_probes[j]["s"]
        left = [s*a for a in C[i]]
        right = [v*b for b in D[j]]
        forms[i, j] = [c*h, 0, *[-h*a for a in left], *[-c*b for b in right],
                       *[a*b for a in left for b in right]]
    return forms
