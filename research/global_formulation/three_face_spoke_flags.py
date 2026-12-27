"""Count compact quadrilateral flags in complete three-faces.

For each compact quadrilateral Q of an edge-simple finite-volume chamber,
choose one of its n-2 containing three-faces G. A base vertex is finite and
trivalent in G. Its third edge, leaving Q, is its spoke. In G the four
planes neighboring Q along its sides form a cyclic list. Their consecutive
dihedrals are the spoke dihedrals. These planes have nonpositive pairwise
Gram products: projection off the common spherical supporting diagram
subtracts an entrywise nonnegative Gram correction.

Suppose all four spoke dihedrals are right. The Gram of the side normals
splits into two orthogonal opposite pairs. Both cannot be indefinite in
Lorentz signature (3,1). If one pair has positive-definite Gram, each
neighboring triple containing that pair has positive-definite Gram and
meets in G. Indeed the orthogonal projection of an interior timelike point
to those planes is strict against every other wall, by the inverse-positive
Gram argument in Section 2 of manuscripts/finite_volume57_consolidated.tex.
The two opposite triangular sides thereby have apices where the two spokes
from their base edge meet. The four base vertices are trivalent. Deleting
the two apices from G's graph disconnects the base from any further vertex,
contrary to three-connectivity of the bounded Klein closure (Balinski).
The six vertices give a triangular prism: the two apices must be adjacent
by minimum degree three. In the singular opposite-pair case its positive
null combination gives a common feasible ideal point of all four planes.
Their intersections with the base contain all four base edges; their common
apex and the base bound the quadrangular pyramid. Equivalently each spoke
joins its base vertex to the apex by convexity, and removing the apex
precludes further vertices by three-connectivity. In the prism both apices
are finite by the positive-definite triples; its two triangle ends are
compact. In the pyramid each of the four triangle sides has one ideal vertex.

A triangular prism permits at most one quadrilateral with four right
spokes. Two such quadrilaterals make both end planes orthogonal to all
three lateral planes. The end planes are ultraparallel: their faces are
disjoint even in the Klein closure, so projection or the positive null
combination excludes a positive semidefinite pair. Their orthogonal
complement is positive definite. The three lateral normals cannot lie in
it: a definite Gram would give a common point of the lateral faces; a
singular positive semidefinite Gram would have a nonnegative kernel vector
on a singular connected component, whose nonzero null root combination
is impossible in a positive space (test against an interior point).
The quadrangular pyramid has only one quadrilateral. Consequently each
exceptional flag uses a different three-face, charging two compact triangle
incidences or four one-ideal triangle incidences. Every triangle has exactly
n-2 three-cofaces.

At a compact quadrilateral corner with tree marks a,b and coface wall z,
the spoke is acute precisely when a,b are connected in F-z. This follows
by eliminating W-{z} from the tree F and testing the projected Gram
entry of a,b. It occurs n-1-d times for marks at distance d in one tree,
and zero times for marks in distinct trees. Allowing the acute finite
corners of mixed quadrilaterals in this upper budget is conservative.
Thus, with A the finite acute quadrilateral corner count and T_j the
triangles with j ideal vertices, a necessary inequality is

  (n-2)(Q_compact-A) + sum_{finite acute quad corners} (d-1)
                                      <= (n-2)(T_0/2+T_1/4).

All extensive counts are divided by f_2. For the distance sum use complete
spherical pair supplies and the retained coarse/ordinary/direct/loss
populations. The optional squared-cosine prices use the same moment as the
parent's finite_angle_spectrum. For a cell with gap g=d-1 and mass w,
threshold b and slope s give g >= b+s*x-(b+s*x-g)_+. Sum the positive
parts over all available native pairs, choosing the adverse endpoint of
any angle enclosure. The lift is uniform; this implementation uses n=57.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product

from . import coarse_face_capacity as coarse, conic, data
from . import finite_angle_spectrum as spectrum, marked_wall_face_payments as marked
from . import shared_mixed_edges as mixed


BANK = "three_face_spoke_flags"
SOURCE = "research/global_formulation/three_face_spoke_flags.py"
SOURCES = tuple(sorted({*spectrum.SOURCES, *marked.SOURCES, SOURCE,
                        "research/global_formulation/finite_angle_spectrum.py",
                        "manuscripts/finite_volume57_consolidated.tex"}))
N = mixed.N
CELLS = (("direct", "ordinary"), ("coarse_only", "loss"), ("uncovered",))


@cache
def _table(t):
    kind, rank = t
    graph = data.graph(kind, rank)
    inverse = spectrum._inverse(data.rational_root_Gram(*t)) if kind in ("E", "F") else None
    literal = _literal()
    bins = Counter()
    for a in range(rank):
        distances = coarse._distances(graph, a)
        for b in range(a+1, rank):
            d = distances[b]
            w = literal.finite_same_weight(t, a, b)
            k = int(rank <= 17 or d <= 9)
            loss = int(rank > 17 and d == 9 and min(len(graph[a]), len(graph[b])) > 1)
            direct = int(d == 1)
            shares = (direct, w-direct, k-w-loss, loss, 1-k)
            if min(shares) < 0 or sum(shares) != 1:
                raise ValueError("Finite distance shares disagree with native payments")
            lo, hi = spectrum._interval(kind, rank, a, b, inverse)
            for cell, mass in zip(("direct", "ordinary", "coarse_only", "loss", "uncovered"), shares):
                if mass:
                    bins[cell, d-1, lo, hi] += mass
    return bins


@cache
def _literal():
    return data.literal_module()


def _margins(parent):
    w, coarse_only, uncovered = spectrum._group_scales("quad")
    direct = {"quad_finite_direct": F(1)}
    loss = marked._margins(set(parent["variables"]))["quad_loss_finite"]
    return dict(direct=direct, ordinary=conic.plus(w, conic.times(-1, direct)),
                coarse_only=conic.plus(coarse_only, conic.times(-1, loss)),
                loss=loss, uncovered=uncovered)


def _base():
    r = N-2
    return conic.form(triangles_with_0_ideals=F(r, 2), triangles_with_1_ideals=F(r, 4),
                      quad_0_ideal_0_mixed_sides=-r, quadrilaterals=4*r,
                      quad_ideal_corner=-r, quad_right_corner=-r)


def _adjusted(g, lo, hi, slope):
    return g-slope*(hi if slope >= 0 else lo)


def _threshold(total, mass):
    """A bounded maximizing hinge threshold even on exterior screening points."""
    if not total:
        return F(0)
    running = F(0)
    for b in sorted(total):
        running += total[b]
        if running >= mass:
            return b
    return max(total)


def _prices(parent, point, finite, unit, slopes):
    margins = _margins(parent)
    masses = {cell: conic.value(form, point) for cell, form in margins.items()}
    available = Counter()
    for t, slot in finite.items():
        occupation = unit*point[slot]
        if occupation:
            for key, count in _table(t).items():
                available[key] += occupation*count
    choices = {}
    for cells, label in zip(CELLS, spectrum.CLASSES):
        best = None
        for slope in slopes:
            hist = defaultdict(Counter)
            for (cell, g, lo, hi), count in available.items():
                if cell in cells:
                    hist[cell][_adjusted(g, lo, hi, slope)] += count
            thresholds = {c: _threshold(hist[c], masses[c]) for c in cells}
            score = slope*point["quad_finite_angle_"+label]
            for c, b in thresholds.items():
                score += b*masses[c]-sum((b-k)*m for k, m in hist[c].items() if k < b)
            if best is None or score > best[0]:
                best = score, slope, thresholds
        choices[label] = dict(slope=best[1], thresholds=best[2])
    return choices


def row(parent, choices):
    """Reconstruct an unconditional original-coordinate cut for rational prices."""
    finite, _, scale, _ = mixed._populations(parent)
    unit = scale/N**3
    margins = _margins(parent)
    terms = [_base()]
    prices = {}
    for cells, label in zip(CELLS, spectrum.CLASSES):
        b = choices[label]["thresholds"]
        if set(b) != set(cells):
            raise ValueError("Incomplete native distance prices")
        s = F(choices[label]["slope"])
        terms.append({"quad_finite_angle_"+label: -s})
        for c in cells:
            prices[c] = F(b[c]), s
            terms.append(conic.times(-F(b[c]), margins[c]))
    cap = {}
    for t, slot in finite.items():
        cost = F(0)
        for (c, g, lo, hi), m in _table(t).items():
            b, s = prices[c]
            deficit = b-_adjusted(g, lo, hi, s)
            if deficit > 0:
                cost += deficit*m
        if cost:
            cap[slot] = unit*cost
    return conic.plus(*terms, cap)


def row_candidates(parent, point):
    """Return both the univariate and angle-priced cut, including positive slacks."""
    finite, _, scale, _ = mixed._populations(parent)
    records = []
    for tag, slopes in (("distance", (0,)), ("distance_angle", (0,-6,6,-12,12,-24,24))):
        choices = _prices(parent, point, finite, scale/N**3, slopes)
        form = row(parent, choices)
        records.append((BANK+"_"+tag, form,
                        dict(prices=choices, source_slack=conic.value(form, point))))
    return records


def local_checks():
    for t in (("A", 5), ("D", 6), ("E", 6), ("I", 2)):
        graph = data.graph(*t)
        for i, j in combinations(range(len(graph)), 2):
            d = coarse._distances(graph, i)[j]
            split = 0
            for z in set(range(len(graph)))-{i, j}:
                seen, stack = {i}, [i]
                while stack:
                    new = graph[stack.pop()]-seen-{z}
                    seen.update(new)
                    stack.extend(new)
                split += j not in seen
            if split != d-1:
                raise ValueError("Native forest internal-wall formula failed")
        if sum(_table(t).values()) != len(graph)*(len(graph)-1)//2:
            raise ValueError("A spherical pair disappeared from the split")
    for state in product((0,1), repeat=6):
        if not any(state):
            continue
        exceptional = [k for k in range(3)
                       if all(not state[3*end+i] for end in range(2) for i in range(3) if i != k)]
        if len(exceptional) > 1:
            raise ValueError("A triangular prism double-counted an exceptional flag")
    return dict(spherical_types_checked=4, prism_end_angle_statuses=63,
                triangle_cofaces_per_triangle=N-2, supporting_diagram_source="full finite census")
