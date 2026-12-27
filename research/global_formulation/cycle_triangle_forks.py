"""Every underpaid acute single-ideal cycle triangle consumes a fork and a path.

Take the cycle contacts of the third wall x as in cycle_double_finite.
Only adjacent marks a,b on a triangle with two acute finite corners still
need consideration. If x touches both marks, each finite mark is direct.
Otherwise x touches just j. Its two Schur windows put j at distance <=2
from both marks. Up to dihedral symmetry j,a,b are consecutive. In T-b,
j has one long arm and two one-edge arms to a and x. This finite tree is
D_(r+1): at rank at least ten no finite tree allows a second fork or two
arms of length at least two. The cycle has no native spectator contact;
any extension through x would extend its short fork arm. Thus the fork
is a whole component, xj is simple and x misses every spectator white at
both finite corners. In T-a, x extends the terminal j to give the whole
path A_(r+1) with x,b at opposite ends. Call these triangles exceptions.
Every other acute single-ideal long-cycle triangle pays three units.

The two finite pairs of an exception are nondirect. Their squared cosines
are (r-1)^2/(r+1)^2 and 1/(r+1)^2 from the fork and the opposite ends.
There is one fork or end pair per component. Two-ideal cycle triangles
also use a D fork pair, disjoint from an exception. A specific finite
marked pair belongs to just one two-face. On the exceptional A pair we
retain its literal atom-1 payment if no contextual mark can use it,
and zero otherwise.

At the right finite neighbor of a single-ideal right triangle the wall x
is orthogonal to the retained cycle path, by the projection and strict
inverse positivity on its component. The positive affine kernel forces
x to touch the missing mark a, giving a direct mark at the other finite
neighbor. The right/acute finite supplies below count distinct corners.
All long-cycle ranks and arbitrary spectator products enter this lift.
"""
from fractions import Fraction as F

from . import conic, cycle_double_finite as previous, cycle_finite_endpoints as ends
from . import data, product_cycle_triangles as triangles, shared_mixed_edges, supporting_counts
from .moments import Program


N, RANKS = ends.N, ends.RANKS
BANK = "cycle_triangle_forks"
SOURCES = (*previous.SOURCES, "research/global_formulation/cycle_double_finite.py")


def _end_payment(r, literal):
    if any(kind == ("A",r+1) and distance == r
           for kind,distance in zip(data.SAME_TYPES,data.SAME_DISTANCE,strict=True)):
        return F(0)
    return F(literal.finite_same_weight(("A",r+1),0,r))


def _original_row(parent, name, unit):
    matches = [b["entries"][0][0] for b in parent["blocks"] if b["name"] == name]
    if len(matches)!=1 or F(matches[0].get(unit,0))<=0:
        raise ValueError(f"Cannot recover parent units for {name}")
    return conic.times(1/F(matches[0][unit]), matches[0])


def extend(parent):
    metadata = parent["metadata"]
    banks = metadata["moment_coordinates"]
    if previous.BANK not in banks or BANK in banks:
        raise ValueError("The registered double-finite triangle split is required")
    finite, _, scale, _ = shared_mixed_edges._populations(parent)
    literal = data.literal_module()
    program, names = Program(), []
    excess, direct, ordinary, angles = [], [], [], []
    for r in RANKS:
        prefix = f"long_cycle_{r}_"
        def get(key):
            return conic.form(**{prefix+key:1})
        ename = prefix+"single_fork_path_exception"
        e = conic.form(**{ename:1})
        names.append(ename)
        program.ge(prefix+"fork_path_exception_nonnegative",e)
        acute, twin = get("one_ideal_no_right"), get("two_ideal")
        adjacent = triangles.difference(acute,get("single_nonright_nondirect"))
        remaining = triangles.difference(adjacent,e)
        if r < N-1:
            remaining = triangles.difference(remaining,get("both_connected_direct"))
        program.ge(prefix+"fork_path_distinct_direct_cases",remaining)
        for kind,used in (("A",e),("D",conic.plus(e,twin))):
            available = conic.form(**{finite[kind,r+1]:scale/N**3})
            program.ge(prefix+f"fork_path_complete_{kind}_capacity",triangles.difference(available,used))
        w = _end_payment(r,literal)
        excess.append(conic.plus(acute,twin,conic.times(w-1,e)))
        direct.append(conic.plus(get("one_ideal_one_right"),conic.times(2,triangles.difference(adjacent,e))))
        ordinary.append(conic.times(1+w,e))
        cost = F((r-1)**2+1,(r+1)**2)-F(2,N*N)
        angles.append(conic.times(cost,e))
    program.ge("cycle_all_nonright_ordinary_surplus",triangles.difference(
        conic.form(triangle_atom1=1,triangle_atom2=1,triangles=-2),conic.plus(*excess)))
    program.ge("cycle_direct_right_and_acute_neighbors",triangles.difference(
        conic.form(triangle_finite_direct=1),conic.plus(*direct)))
    program.ge("cycle_exception_paid_nondirect_both_finite",triangles.difference(
        _original_row(parent,"long_cycle_finite_paid_nondirect_supply","triangle_atom1"),conic.plus(*ordinary)))
    program.ge("cycle_exception_cosines_both_finite",triangles.difference(
        _original_row(parent,"long_cycle_double_finite_cosine_supply","triangle_angle_square"),conic.plus(*angles)))
    details = dict(dimension=N, cycle_ranks=list(RANKS), new_counts=len(names),
                   added_scalar_rows=len(program.blocks), proof="research/global_formulation/cycle_triangle_forks.py")
    meta = dict(metadata, moment_coordinates={**banks,BANK:[[[v],v] for v in names]},
                measure_mass_scales={**metadata["measure_mass_scales"],BANK:1},cycle_triangle_forks=details)
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*program.blocks],parent["equations"],meta),details


def local_checks():
    literal = data.literal_module()
    for r in RANKS:
        m = r+1
        possible = {j for j in range(2,m) if min(j,m-j)<=2 and min(j-1,m+1-j)<=2}
        if possible!={2,m-1}:
            raise ValueError("An adjacent singleton avoids the three consecutive cycle nodes")
        cycle = data.graph("A",r,True)
        for deleted, kind, expected_dist in ((1,"A",r),(2,"D",2)):
            nodes = set(range(m))-{deleted}
            graph = [{j:3 for j in row} for row in cycle]+[{0:3}]
            graph[0][m] = 3
            nodes.add(m)
            if supporting_counts.family(graph,nodes)!=kind:
                raise ValueError("The exceptional finite diagram has the wrong family")
            surviving = 3-deleted
            reached, layer, distance = {m}, {m}, 0
            while surviving not in reached:
                layer = {j for i in layer for j in graph[i] if j in nodes}-reached
                if not layer:
                    raise ValueError("An exceptional finite marking lies in different components")
                reached.update(layer)
                distance += 1
            if distance!=expected_dist:
                raise ValueError("The exceptional finite mark has incorrect native distance")
        if not 0 <= _end_payment(r,literal) <= 1:
            raise ValueError("Unexpected ordinary finite end-pair payment")
    return dict(ranks_checked=len(RANKS), reconstructed_complete_finite_diagrams=2*len(RANKS),
                singleton_contact_positions_per_adjacent_pair=2, all_spectators_allowed=True)
