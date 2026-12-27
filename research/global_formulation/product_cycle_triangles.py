"""Face populations for all long affine cycles including product cusps.

See product_cycle_triangles.md for the uniform lift and incidence units.
"""
from fractions import Fraction as F
from . import conic, cycle_finite_endpoints as ends, data, shared_mixed_edges, supporting_counts
from .moments import Program

N, RANKS = 57, ends.RANKS
SOURCES = (*ends.SOURCES, "research/global_formulation/product_cycle_triangles.md",
           "research/global_formulation/triangle_schur_capacity.py", data.LITERAL)
BANK = "long_cycle_triangle_counts"


def difference(a, b):
    return conic.plus(a, conic.times(-1, b))


def cycle_payments(r, literal):
    m = r + 1
    paid = sum((F(literal.affine_weight("A", m, 0, j)) for j in range(1, m)), F(0)) / 2
    return F(1), paid - 1, F(r, 2) - paid


def extend(parent):
    old = parent["metadata"]
    finite, ideal, sf, si = shared_mixed_edges._populations(parent)
    if old["threshold"] != N or old["upper_dimension"] != N or BANK in old["moment_coordinates"]:
        raise ValueError("Expected the dimension-57 parent without cycle-triangle counts")
    finite_endpoints = ends.row_forms(parent)
    p, variables = Program(), []
    literal = data.literal_module()
    buckets = {k: [] for k in ("faces", "right", "nonright_faces", "finite", "forks",
                               "fork_cosine", "direct", "nondirect",
                               "outside_direct", "outside_nondirect", "outside_unpaid")}
    for r in RANKS:
        prefix = f"long_cycle_{r}_"
        def count(role):
            name = prefix + role
            variables.append(name)
            row = conic.form(**{name: 1})
            p.ge(name+"_nonnegative", row)
            return row
        acute = count("one_ideal_no_right")
        right = count("one_ideal_one_right")
        twin = count("two_ideal")
        single_direct = count("one_ideal_direct_mark")
        single = conic.plus(acute, right)
        direct = conic.plus(single_direct, conic.times(2, twin))
        nondirect = difference(single, single_direct)
        inside = conic.plus(conic.times(2, acute), right, conic.times(2, twin))
        factor = conic.form(**{ideal["A", r]: si / N})
        finite_fork = conic.form(**{finite["D", r+1]: sf / N**3})
        end = finite_endpoints[r]
        inside_capacity = conic.plus(conic.times(4, end["inside3"]), conic.times(2, end["inside4"]))
        p.ge(prefix+"single_direct_capacity", nondirect)
        p.ge(prefix+"attached_endpoint_capacity", difference(inside_capacity, inside))
        p.ge(prefix+"right_endpoint_capacity", difference(conic.times(4, end["outside"]), right))
        p.ge(prefix+"fork_capacity", difference(finite_fork, twin))
        p.ge(prefix+"direct_cycle_pairs", difference(factor, direct))
        p.ge(prefix+"other_eligible_cycle_pairs", difference(conic.times(3, factor), nondirect))
        d, w, u = cycle_payments(r, literal)
        for k, value in dict(
                faces=conic.plus(single, twin), right=right, nonright_faces=conic.plus(acute,twin),
                finite=conic.plus(conic.times(2,single),twin), forks=twin,
                fork_cosine=conic.times(F((r-1)**2,(r+1)**2), twin),
                direct=direct, nondirect=nondirect,
                outside_direct=difference(conic.times(d, factor),direct),
                outside_nondirect=difference(conic.times(w, factor),nondirect),
                outside_unpaid=conic.times(u, factor)).items():
            buckets[k].append(value)
        budget = conic.plus(conic.times(2,end["inside3"]),end["inside4"],conic.times(2,end["outside"]))
        p.ge(prefix+"weighted_endpoint_capacity", difference(budget, conic.plus(single,conic.times(2,twin))))

    total = {k: conic.plus(*rows) for k,rows in buckets.items()}
    def capacity(label, available, used):
        p.ge("long_cycle_"+label, difference(available, used))
    def outside(field):
        return conic.form(**{"quad_"+field: 1, "residual_"+field: 1})

    capacity("distinct_triangles", conic.form(triangles=1), total["faces"])
    capacity("right_triangles", conic.form(triangle_right_corner=1), total["right"])
    capacity("nonright_triangles", conic.form(triangles=1,triangle_right_corner=-1), total["nonright_faces"])
    capacity("finite_corner_count", conic.form(triangles=3, triangle_ideal_corner=-1,
             triangle_right_corner=-1), difference(total["finite"],total["right"]))
    capacity("triangle_direct", conic.form(triangle_ideal_direct=1),total["direct"])
    capacity("triangle_paid_nondirect", conic.form(triangle_atom2=1,triangle_ideal_direct=-1),total["nondirect"])
    capacity("elsewhere_direct", outside("ideal_direct"), total["outside_direct"])
    capacity("elsewhere_paid_nondirect", difference(outside("atom2"), outside("ideal_direct")),
             total["outside_nondirect"])
    capacity("elsewhere_unpaid", difference(outside("ideal_corner"), outside("atom2")),total["outside_unpaid"])
    capacity("finite_fork_payment", conic.form(triangle_atom1=1), total["forks"])
    capacity("finite_fork_cosines", conic.form(triangle_angle_square=1,triangle_ideal_corner=-1,
             triangle_finite_direct=F(-1,4)), total["fork_cosine"])
    details = dict(rank_range=[9,N-1], affine_type="A", all_other_components_unrestricted=True,
                   occupancy_roles=["one_ideal_no_right","one_ideal_one_right","two_ideal","one_ideal_direct_mark"],
                   new_counts=len(variables), new_scalar_rows=len(p.blocks), common_finite_endpoint_bonds=[3,4],
                   proof="research/global_formulation/product_cycle_triangles.md")
    meta = dict(old, moment_coordinates={**old["moment_coordinates"],BANK:[[[v],v] for v in variables]},
                measure_mass_scales={**old["measure_mass_scales"],BANK:1}, product_cycle_triangles=details)
    return conic.model([*parent["variables"],*variables],[*parent["blocks"],*p.blocks],parent["equations"],meta), details


def long_paths(graph, deleted):
    unseen = set(range(len(graph))) - {deleted}
    paths = []
    while unseen:
        node = unseen.pop()
        stack, component = [node], {node}
        while stack:
            neighbors = unseen.intersection(graph[stack.pop()])
            component.update(neighbors)
            stack.extend(neighbors)
            unseen.difference_update(neighbors)
        if len(component) < 9:
            continue
        degrees = [len(component.intersection(graph[j])) for j in component]
        if max(degrees) <= 2 and degrees.count(1) == 2 and all(
                bond == 3 for j in component for k,bond in graph[j].items() if k in component):
            paths.append(len(component))
    return paths


def local_checks():
    receipt = ends.local_checks()
    affines = (*data.affine_types(), *((k,r) for k in ("A","B","C","D")
                                      for r in range(data.AFFINE_MINIMUM,N)))
    deletions = 0
    for kind,r in affines:
        graph = supporting_counts.labelled_graph(kind,r,affine=True)
        for a in range(r+1):
            expected = [r] if kind == "A" and r >= 9 else []
            if long_paths(graph,a) != expected:
                raise ValueError("Unexpected affine completion of a long simple path")
            deletions += 1
    literal = data.literal_module()
    for r in RANKS:
        m = r + 1
        if min(cycle_payments(r,literal)) < 0:
            raise ValueError("Negative intrinsic mass")
        if not all(literal.affine_weight("A",m,0,b) == 1 for b in range(1,5)):
            raise ValueError("A triangle-eligible pair lost its ordinary weight")
        if literal.finite_same_weight(("D",m),m-2,m-1) != 1:
            raise ValueError("The finite fork pair must carry weight one")
        for b in range(1,m):
            na, nb = {m-1,1}, {(b-1)%m,(b+1)%m}
            if na-{b} == nb-{0}:
                raise ValueError("Two affine completions agree on all common whites")
        # This column of four times the inverse Gram has one diagonal spin entry.
        g = data.graph("D",m)
        col = [2*(i+1) for i in range(m-2)] + [m,m-2]
        if any(2*col[i]-sum(col[j] for j in g[i]) != 4*int(i==m-2) for i in range(m)):
            raise ValueError("Incorrect finite fork angle")
        window_a = {i % m for i in range(-2,3)}
        window_j = {i % m for i in range(5)}
        if (window_a & window_j)-{0} != {1,2}:
            raise ValueError("Incorrect two-ideal reuse bound")
    return dict(finite_endpoints=receipt, affine_types=len(affines), all_affine_deletions=deletions,
                inverse_fork_columns_checked=len(RANKS), cycle_ranks_checked=list(RANKS))
