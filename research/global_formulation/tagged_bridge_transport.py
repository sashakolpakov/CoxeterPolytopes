"""Follow deep corners of arbitrary spherical components through shared edges.

Tag an unordered triple S of distinct supporting white components, each of
rank at least five, in a two-face. At a finite corner say this tag occurs
if the two sidewalls and S together form a WHOLE connected native
component. Its rank r is fixed by the tag. The other native components
are unrestricted. The projection in finite_quad_core_capacity rules out
a triangle or quadrilateral carrying one fixed tag at all of its corners:
every spectator is orthogonal to both marks at each corner. Only the
three tagged components contribute to the projected Gram. One corner
can own at most one tag, since its marks must belong to the same whole
component. A rank-r occurrence has binom(r-15,2) tagged corners.

On any small polygon, a fixed tag occurs in runs of at most three corners,
each with two boundary sides, counted towards neighbors without that tag.
A residual occurrence is a finite acute corner. Thus the total rank-r
tagged population is at most the residual rank-r tagged mass plus 3/2
times its boundary flag count. Residual corners are disjoint across ranks.

Deleting a mark at a tagged corner leaves exactly two connected parts X,Y
of its original component on the shared edge. Their ranks x,y sum to r-1,
and each is at least five. The other (retained) sidewall belongs to one
of them. Its removal splits that part into two long pieces. There are at
most (x-10)_+ + (y-10)_+ choices: in A,B,D any eligible retained mark
is a path/stem cut between two pieces of rank >=5. At the next FINITE
vertex, deleting its edge node gives the same complete edge diagram. If
the two parts X,Y are exactly the whole deletion of the active component
there, then the tag persists for EVERY one of these faces. Indeed that
component is X plus Y plus the restored node, and removing both face
marks restores the identical three whites. If one endpoint is ideal,
charge the bound on the finite source's actual mixed-edge deletion role.

For a broken finite transition, charge the larger of X,Y, choosing either
in a tie. At its destination this X either comes from the deletion of a
native component T, or is a whole spectator. In the first case use the
actual deletion multiset of T. An allowed Y is another internal part or
an external spectator of rank at most n-rank(T). Exactly two internal
parts are excluded because they restore the tag; a second, external Y
of the same rank can still break it. For each deleted node maximize the
weight over all allowed x. The actual source selects only one pair X,Y
for that physical edge and hence obeys this maximum.

For a whole destination spectator of rank x, the rest is a forest of
rank d=n-x. Its one-node deletion must still contain a component of
rank y=r-1-x. With two intact native y components all d deletions can
qualify. With exactly one, only nodes outside that component qualify.
With none, count deletions yielding a y component inside each native
type, then maximize the additive count at total rank d by a complete
unbounded rank knapsack excluding rank y. Thus this upper bound uses
all spherical forests without enumerating forest types. Summing these
active and spectator budgets over actual component occurrences bounds
every broken incidence, including an edge with tags on both ends.

Any subset of ranks may share one budget of residual finite acute corners.
For exact separation at a specified point take the ranks with positive
tagged population minus transition allowance. No finite configuration is
deleted on the basis of a numerical solution.
"""
from fractions import Fraction as F
from functools import cache

from . import conic, finite_quad_core_capacity as base, mixed_edge_forest_transport as transport
from . import shared_mixed_edges as mixed
from .moments import Program


N = mixed.N
RANKS = tuple(range(17, N+1))
BANK = "tagged_bridge_transport"
SOURCES = tuple(sorted(set((*base.SOURCES, "research/global_formulation/tagged_bridge_transport.py",
    "research/global_formulation/cycle_edge_companions.py"))))


def _weight(x, y):
    if min(x, y) < 5:
        return 0
    return max(x-10, 0) + max(y-10, 0)


@cache
def _profiles():
    return {key:tuple((tuple(s for _,s in signature), multiplicity)
                      for signature,multiplicity in transport._profiles(key, False))
            for key in mixed._types(False)}


@cache
def _spectator_count(d, y):
    if d < y:
        return 0
    if d >= 2*y:
        return d
    # At most one intact y. With none, optimize native deletion yield.
    capacities = [0]*(d+1)
    for (_, rank), profiles in _profiles().items():
        if rank <= d and rank != y:
            count = sum(m for signature,m in profiles if y in signature)
            capacities[rank] = max(capacities[rank], count)
    best = [0]*(d+1)
    for total in range(1, d+1):
        best[total] = max(best[total-rank]+capacities[rank]
                          for rank in range(1,total+1) if rank != y)
    return max(d-y, best[d])


def _active(rank, parent_size, parts):
    best = 0
    for i, x in enumerate(parts):
        y = rank-1-x
        if y < 5 or x < y:
            continue
        other_parts = parts[:i]+parts[i+1:]
        internal = len(other_parts) > 1 and y in other_parts
        external = y <= N-parent_size
        if internal or external:
            best = max(best, _weight(x, y))
    return best


def _rank_net(finite, unit, rank):
    # Positive entries are tagged demand, negative entries are allowances.
    net = {}
    for key, profiles in _profiles().items():
        size = key[1]
        coefficient = base._deep_count(rank) if size == rank else 0
        active = sum(m*_active(rank, size, parts) for parts,m in profiles)
        y = rank-1-size
        spectator = (_weight(size, y)*_spectator_count(N-size, y)
                     if 5 <= y <= size else 0)
        coefficient -= F(3, 2)*(active+spectator)
        if coefficient:
            net[finite[key]] = unit*coefficient
        if size == rank:
            for i,(parts,_) in enumerate(profiles):
                if len(parts) == 2 and _weight(*parts):
                    net[transport._name(False, key, i)] = -F(3, 2)*_weight(*parts)
    return net


def _right_row(parent):
    # A connected-deletion edge normally has <=2 parts; only deleting the
    # D fork yields A_(n-3)+A1+A1. At a disconnected endpoint whose largest
    # component has size <n-3, the exceptions cannot arise. Two native
    # components allow only leaf/singleton removals (<=6), three allow only
    # singleton removals, and four or more cannot yield <=2 edge parts.
    # With largest size s>=n-3 allow all n-s<=3 smaller nodes and giant
    # leaves (<=3). An extra nonleaf in the giant could only produce the
    # exceptional split at s=n-1. In an A/B path at most two such nodes
    # neighbor leaves (so 1+2+2<=6); in D the sole degree-two candidate
    # next to its long leaf leaves D_(n-3) instead of A_(n-3).
    old = base.row_forms(parent)["connected_quad_right_and_boundary"]
    finite, _, scale, _ = mixed._populations(parent)
    factor = F(3, 4)*(N-1)
    fixed = {slot:factor*(6-N)*scale/N**3 for (_,r),slot in finite.items()
             if (N-1)//2 <= r < N}
    # Only mixed edges with an actually connected finite source can occur.
    fixed[transport.MASS] = -factor
    for key,profiles in _profiles().items():
        if key[1] == N:
            for i in range(len(profiles)):
                fixed[transport._name(False, key, i)] = factor
    return conic.plus(old, fixed)


def extend(parent, point=None):
    meta = parent["metadata"]
    if BANK in meta:
        raise ValueError("Repeated tagged bridge family")
    finite, _, scale, _ = mixed._populations(parent)
    nets = {r:_rank_net(finite, scale/N**3, r) for r in RANKS}
    residual = conic.form(large_faces=5, extra_sides=1, residual_ideal_corner=-1,
                          residual_right_corner=-1)
    subsets = [(r,) for r in RANKS] + [RANKS]
    if point is not None:
        # Zero values may be omitted by sparse candidate readers. Every
        # subset has a universal proof, independent of this selection.
        priced = tuple(r for r,net in nets.items()
                       if sum(c*F(point.get(v, 0)) for v,c in net.items()) > 0)
        if priced and priced not in subsets:
            subsets.append(priced)
    p = Program()
    p.ge("connected_quad_six_boundary", _right_row(parent))
    for ranks in subsets:
        row = conic.plus(residual, *(conic.times(-1, nets[r]) for r in ranks))
        p.ge("tagged_bridge_boundary_"+"_".join(map(str,ranks)), row)
    details = dict(ranks=RANKS, minimum_white_rank=5, common_residual_rank_sets=subsets,
                   finite_boundary_endpoint_limit=6, added_variables=0,
                   added_scalar_rows=len(p.blocks))
    return conic.model(parent["variables"], [*parent["blocks"],*p.blocks], parent["equations"],
                       dict(meta, **{BANK: details})), details


def _actual_transition_budget(forest, r):
    """Direct per-edge split count for a complete finite endpoint fixture."""
    total = 0
    for index,key in enumerate(forest):
        spectators = tuple(k[1] for i,k in enumerate(forest) if i != index)
        for parts,m in _profiles()[key]:
            sizes = parts + spectators
            cap = 0
            for j,x in enumerate(sizes):
                for k in range(j):
                    y = sizes[k]
                    if x+y+1 != r or (j<len(parts) and len(parts)==2):
                        continue
                    cap = max(cap, _weight(x, y))
            total += m*cap
    return total


def local_checks():
    if (_spectator_count(5, 5), _spectator_count(6, 5), _spectator_count(10, 5)) != (0, 3, 10):
        raise ValueError("Intact and broken spectator rank cases have incorrect multiplicities")
    forests = ([("D",57)], [("A",56),("A",1)], [("A",28),("D",29)],
               [("D",30),("A",17),("A",10)], [("A",19)]*3,
               [("A",11),("A",11),("B",11),("D",24)])
    for forest in forests:
        if sum(t[1] for t in forest) != N:
            raise ValueError("A finite endpoint fixture lacks full rank")
        for r in RANKS:
            cap = 0
            for key in forest:
                size = key[1]
                cap += sum(m*_active(r, size, parts) for parts,m in _profiles()[key])
                y = r-1-size
                if 5 <= y <= size:
                    cap += _weight(size, y)*_spectator_count(N-size, y)
            if cap < _actual_transition_budget(forest, r):
                raise ValueError("The endpoint capacity misses a broken tagged split")
    for r in RANKS:
        for kind in ("A", "B", "D"):
            marks = sum(m*_weight(*parts) for parts,m in _profiles()[kind,r] if len(parts)==2)
            if marks != 2*base._deep_count(r):
                raise ValueError("Tagged source deletion weights fail the two-edge identity")
    stub = mixed._fixture()
    extra = [transport.MASS, "large_faces", "extra_sides", "residual_right_corner",
             "quadrilaterals", "quad_right_corner"]
    for key,profiles in _profiles().items():
        if key[1] in RANKS:
            extra.extend(transport._name(False, key, i) for i in range(len(profiles)))
    fixture = conic.model([*stub["variables"], *extra], [], (), stub["metadata"])
    child, details = extend(fixture)
    if len(child["blocks"]) != len(RANKS)+2:
        raise ValueError("Tagged rank family lost a scalar row")
    return dict(dimensions=[N], demand_ranks=RANKS, endpoint_profile_fixtures=len(forests),
                complete_source_double_count=True, knapsack_three_cases=True,
                added_scalar_rows=details["added_scalar_rows"])
