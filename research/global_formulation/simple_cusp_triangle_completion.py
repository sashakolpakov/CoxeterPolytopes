"""Shared simple-cusp completions and finite endpoint budgets, dimension57.

Every connected spherical rank56 edge has type A/B/D. An ideal endpoint
of such an edge is simple: the diagram at an edge of a product cusp is a
nonempty spherical factor from EVERY affine factor, hence cannot be
connected when there is more than one factor. Its complete affine diagram
is therefore one of A/B/C/D of rank56.

At a simple cusp T mark a,b. If T-a and T-b are connected with types in
a chosen nonempty S subset {A,B,D}, a triangular face has the SAME third
wall x at its other corners. Test EVERY affine completion of both edges.
A cycle completes the A56 path by joining both ends with label3. In an
affine tree the removed node must be a leaf; its single contact is
transported by complete edge-labeled ROOTED tree isomorphism, retaining
the native contact label. Compare the resulting sparse profiles on
T-{a,b}; equality checks labels AND all absences. A failed match means
that a triangle at this corner has at least one finite neighbor.

Assign each such triangular corner to one finite neighbor along an S
edge. A fixed finite endpoint can be charged only by corners at its
unique opposite ideal endpoint; bound their paid/unpaid/total weights by
the maximum over ALL simple affine completions and Schur-eligible marks.
Other forced corners consume nontriangular ideal paid/unpaid/total mass.
The finite endpoint census includes every connected rank57 A/B/D
deletion and the disconnected vertex s56+A1. This controls reuse.

All templates and all nonempty subsets are used. Full forced-pair census
does NOT discard Schur-ineligible pairs (they must lie off triangles).
Only the finite endpoint maxima use the earlier necessary Schur masks.
Every original coordinate/row is retained; no new coordinates are added.
No scientific work runs on import.
"""

from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from . import conic, data, shared_mixed_edges, supporting_counts
from . import triangle_schur_capacity as triangle
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
N, R = 57, 56
SPHERICAL = ("A", "B", "D")
AFFINE = ("A", "B", "C", "D")
BANKS = ("paid", "unpaid", "total")
SUBSETS = tuple(s for size in range(1, 4) for s in combinations(SPHERICAL, size))
SOURCES = (
    "research/global_formulation/simple_cusp_triangle_completion.py",
    "research/global_formulation/shared_mixed_edges.py",
    "research/global_formulation/triangle_schur_capacity.py",
    "research/global_formulation/supporting_counts.py",
    "research/global_formulation/finite_rank_packing.py",
    "research/global_formulation/cusp_rank_lift.py", "research/global_formulation/data.py",
    "research/global_formulation/conic.py", "research/global_formulation/moments.py",
    "manuscripts/finite_volume57_consolidated.tex", data.LITERAL,
)


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _freeze(graph, keep=None):
    nodes = set(range(len(graph))) if keep is None else set(keep)
    return tuple((i, tuple(sorted((j, label) for j, label in graph[i].items() if j in nodes)))
                 for i in sorted(nodes))


@cache
def _full(kind, affine):
    return _freeze(supporting_counts.labelled_graph(kind, R if affine else N, affine))


def _delete(graph, deleted):
    return tuple((i, tuple((j, label) for j, label in row if j != deleted))
                 for i, row in graph if i != deleted)


def _connected(graph):
    if not graph:
        return False
    adjacency = {i: dict(row) for i, row in graph}
    seen, pending = {graph[0][0]}, [graph[0][0]]
    while pending:
        for j in adjacency[pending.pop()]:
            if j not in seen:
                seen.add(j); pending.append(j)
    return len(seen) == len(graph)


@cache
def _root_codes(graph):
    """Complete native-labeled rooted-tree forms, independent of numbering."""
    if not _connected(graph) or sum(len(row) for _, row in graph) != 2*(len(graph)-1):
        raise ValueError("Rooted completion comparison requires a connected tree")
    adjacency = {i: dict(row) for i, row in graph}
    @cache
    def directed(node, parent):
        return tuple(sorted((label, directed(j, node)) for j, label in adjacency[node].items()
                            if j != parent))
    return {i: directed(i, -1) for i in adjacency}


@cache
def _finite_code(kind):
    graph = _freeze(supporting_counts.labelled_graph(kind, R, False))
    return min(_root_codes(graph).values())


def _signature(graph):
    code = min(_root_codes(graph).values())
    found = [kind for kind in SPHERICAL if code == _finite_code(kind)]
    if len(found) != 1:
        raise ValueError("A connected rank56 deletion is not a unique complete A/B/D type")
    return found[0]


@cache
def _edge(kind, deleted):
    graph = _full(kind, True)
    # Connected deletion in a tree is exactly a leaf deletion; every
    # deletion in the complete affine-A cycle is connected.
    if kind != "A" and len(dict(graph)[deleted]) != 1:
        return None
    remaining = _delete(graph, deleted)
    if len(remaining) != R or not _connected(remaining):
        raise ValueError("A declared connected affine deletion is incomplete")
    return _signature(remaining), remaining


@cache
def _completion_rules():
    """ALL tree leaf additions, including native contact label3 or4."""
    rules = {kind: set() for kind in SPHERICAL}
    witnesses = []
    for kind in ("B", "C", "D"):
        graph = _full(kind, True)
        for deleted, row in graph:
            if len(row) != 1:
                continue
            signature, remaining = _edge(kind, deleted)
            neighbor, label = row[0]
            rules[signature].add((_root_codes(remaining)[neighbor], label))
            witnesses.append(dict(affine_type=kind, deleted_node=deleted,
                edge_type=signature, contact_node=neighbor, contact_label=label))
    return rules, tuple(witnesses)


@cache
def _profiles(kind, deleted):
    edge = _edge(kind, deleted)
    if edge is None:
        return ()
    signature, graph = edge
    rules, _ = _completion_rules()
    profiles = set()
    if signature == "A":
        ends = tuple(i for i, row in graph if len(row) == 1)
        if len(ends) != 2:
            raise ValueError("An affine-A completion needs both path ends")
        profiles.add(tuple((i, 3) for i in ends))
    for node, code in _root_codes(graph).items():
        for native_code, label in rules[signature]:
            if code == native_code:
                profiles.add(((node, label),))
    if not profiles:
        raise ValueError("An original affine endpoint lost its own completion")
    return tuple(sorted(profiles))


def _simultaneous(kind, a, b):
    # T-a contains b and T-b contains a. Removing these respective marks
    # leaves the SAME actual white wall identities, so no relabeling here.
    left = {tuple((i, label) for i, label in p if i != b) for p in _profiles(kind, a)}
    right = {tuple((i, label) for i, label in p if i != a) for p in _profiles(kind, b)}
    return bool(left & right)


@cache
def _masks(kind):
    return tuple(triangle.contacts(kind, R))


@cache
def coefficients():
    """Full pair census, ALL endpoint maxima and complete finite deletions."""
    literal = data.literal_module()
    forced = {"".join(subset): {kind: {bank: F(0) for bank in BANKS} for kind in AFFINE}
              for subset in SUBSETS}
    maxima = {signature: {bank: F(0) for bank in BANKS} for signature in SPHERICAL}
    maximizers, pair_counts, connected = {}, {}, {}
    for kind in AFFINE:
        deletion = {a: _edge(kind, a) for a in range(N)}
        good = [a for a in range(N) if deletion[a] is not None]
        connected[kind] = {signature: sum(deletion[a][0] == signature for a in good)
                           for signature in SPHERICAL}
        masks = _masks(kind)
        for a in good:
            signature = deletion[a][0]
            budget = {bank: F(0) for bank in BANKS}
            for b in range(N):
                if a == b or not (masks[a] & masks[b]):
                    continue
                paid = F(literal.affine_weight(kind, N, a, b))
                if not 0 <= paid <= 1:
                    raise ValueError("An affine paid weight lies outside[0,1]")
                budget["paid"] += paid
                budget["unpaid"] += 1-paid
                budget["total"] += 1
            for bank in BANKS:
                if budget[bank] > maxima[signature][bank]:
                    maxima[signature][bank] = budget[bank]
                    maximizers[signature, bank] = dict(affine_type=kind, deleted_node=a,
                                                       maximum=budget[bank])
        tested = matched = failed = 0
        for a, b in combinations(good, 2):
            tested += 1
            if _simultaneous(kind, a, b):
                matched += 1
                continue
            failed += 1
            paid = F(literal.affine_weight(kind, N, a, b))
            if not 0 <= paid <= 1:
                raise ValueError("A forced corner has invalid literal paid weight")
            signatures = {deletion[a][0], deletion[b][0]}
            for subset in SUBSETS:
                if signatures <= set(subset):
                    bank = forced["".join(subset)][kind]
                    bank["paid"] += paid
                    bank["unpaid"] += 1-paid
                    bank["total"] += 1
        pair_counts[kind] = dict(connected_marks=len(good), tested_pairs=tested,
                                compatible_pairs=matched, forced_pairs=failed)
    finite_deletions = {}
    for kind in SPHERICAL:
        graph = _full(kind, False)
        counts = {signature: 0 for signature in SPHERICAL}
        for deleted, row in graph:
            if len(row) != 1:
                continue
            remaining = _delete(graph, deleted)
            counts[_signature(remaining)] += 1
        finite_deletions[kind] = counts
    return dict(forced_pair_sums=forced, finite_endpoint_maxima=maxima,
        endpoint_maximizers={f"{kind}_{bank}": value for (kind, bank), value in maximizers.items()},
        connected_deletion_census=connected, simultaneous_pair_census=pair_counts,
        finite_connected_rank57_deletions=finite_deletions,
        tree_completion_witnesses=list(_completion_rules()[1]))


def row_forms(parent):
    finite, ideal, finite_scale, ideal_scale = shared_mixed_edges._populations(parent)
    bank = coefficients()
    endpoint = {}
    for signature in SPHERICAL:
        # A connected finite rank57 component describes the whole vertex.
        # A rank56 component necessarily has exactly one A1 companion.
        row = {finite[signature, R]: finite_scale/F(N**3)}
        for kind in SPHERICAL:
            count = bank["finite_connected_rank57_deletions"][kind][signature]
            if count:
                row = conic.plus(row, conic.form(**{finite[kind, N]: finite_scale*F(count, N**3)}))
        endpoint[signature] = row
    outside = dict(
        paid=conic.form(quad_atom2=1, residual_atom2=1),
        unpaid=conic.form(quad_ideal_corner=1, residual_ideal_corner=1, quad_atom2=-1, residual_atom2=-1),
        total=conic.form(quad_ideal_corner=1, residual_ideal_corner=1))
    rows, forced_forms, finite_forms = {}, {}, {}
    for subset in SUBSETS:
        tag = "".join(subset)
        forced_forms[tag], finite_forms[tag] = {}, {}
        for mode in BANKS:
            census = conic.plus(*(conic.form(**{ideal[kind, R]:
                ideal_scale*bank["forced_pair_sums"][tag][kind][mode]/(N*N)}) for kind in AFFINE))
            capacity = conic.plus(*(conic.times(bank["finite_endpoint_maxima"][s][mode], endpoint[s]) for s in subset))
            forced_forms[tag][mode], finite_forms[tag][mode] = census, capacity
            rows[f"simple_cusp_triangle_completion_{tag}_{mode}"] = conic.plus(
                outside[mode], capacity, conic.times(-1, census))
    if any(not set(row) <= set(parent["variables"]) for row in rows.values()):
        raise ValueError("A simple-cusp completion interface coordinate is absent")
    return rows, dict(complete_census=bank, finite_endpoint_forms=endpoint,
                     forced_corner_forms=forced_forms, finite_budget_forms=finite_forms,
                     nontriangular_ideal_forms=outside)


def extend(parent):
    """Append every nonempty-subset paid/unpaid/total row; no coordinates."""
    before = _bindings()
    if "simple_cusp_triangle_completion" in parent["metadata"]:
        raise ValueError("The simple-cusp completion family is already attached")
    if before[data.LITERAL] != data.LITERAL_SHA256:
        raise ValueError("The retained literal corner weight source changed")
    rows, census = row_forms(parent)
    p = Program()
    for label, row in rows.items():
        p.ge(label, row)
    details = dict(n=N, connected_edge_rank=R, all_nonempty_subsets=[list(s) for s in SUBSETS],
        full_simple_affine_templates=list(AFFINE), connected_edge_types=list(SPHERICAL),
        original_unit_rows=rows, coefficient_census=census,
        added_coordinates=0, added_scalar_rows=len(p.blocks),
        native_contact_labels_and_absences_compared=True,
        all_tree_root_orbits_and_cycle_end_contacts_retained=True,
        full_forced_pair_census_includes_Schur_ineligible_pairs=True,
        finite_endpoint_maxima_use_complete_Schur_eligible_marks=True,
        finite_population_coefficient="scale_F/57^3 times raw count/n",
        simple_cusp_pair_coefficient="scale_I/57^2 times raw rank56 count/n",
        actual_polytope_lift="module derivation: one common third wall, complete affine classification and controlled endpoint charging",
        all_original_rows_and_coordinates_literally_retained=True,
        source_bindings=before, independent_source_review_complete=False,
        accepted_bounds_changed=False)
    child = conic.model(parent["variables"], [*parent["blocks"], *p.blocks], parent["equations"],
        dict(parent["metadata"], simple_cusp_triangle_completion=details))
    if (child["variables"] != parent["variables"] or child["equations"] != parent["equations"]
            or child["blocks"][:len(parent["blocks"])] != parent["blocks"]):
        raise ValueError("Completion rows changed an original coordinate or condition")
    if _bindings() != before:
        raise ValueError("A completion source changed during the extension")
    return child, details


def local_checks():
    """Complete templates, native labels, A-control and exact incidence units."""
    before = _bindings()
    if before[data.LITERAL] != data.LITERAL_SHA256:
        raise ValueError("The retained literal source changed")
    expected_deletions = {
        "A": dict(A=57, B=0, D=0), "B": dict(A=0, B=2, D=1),
        "C": dict(A=0, B=2, D=0), "D": dict(A=0, B=0, D=4)}
    own_completions = relabeled_roots = 0
    for kind in AFFINE:
        for a, adjacent in _full(kind, True):
            edge = _edge(kind, a)
            if edge is None:
                continue
            _, remaining = edge
            if tuple(sorted(adjacent)) not in _profiles(kind, a):
                raise ValueError("An affine template is absent from its own complete additions")
            own_completions += 1
            relabeled = tuple(sorted((N-1-i, tuple(sorted((N-1-j, label) for j, label in row)))
                                     for i, row in remaining))
            old_codes, new_codes = _root_codes(remaining), _root_codes(relabeled)
            if any(old_codes[i] != new_codes[N-1-i] for i in old_codes):
                raise ValueError("Rooted labeled forms depend on node numbering")
            relabeled_roots += len(old_codes)
    bank = coefficients()
    if own_completions != 66 or bank["connected_deletion_census"] != expected_deletions:
        raise ValueError("The complete connected affine deletion census changed")
    if bank["finite_connected_rank57_deletions"] != {
            "A": dict(A=2, B=0, D=0), "B": dict(A=1, B=1, D=0), "D": dict(A=2, B=0, D=1)}:
        raise ValueError("The complete finite rank57 endpoint census changed")
    rules, _ = _completion_rules()
    if rules["A"] or any({label for _, label in rules[s]} != {3, 4} for s in ("B", "D")):
        raise ValueError("A complete tree addition lost a native contact label")
    control = bank["forced_pair_sums"]["A"]
    if (control["A"] != dict(paid=F(285), unpaid=F(1311), total=F(1596))
            or any(any(v for v in control[kind].values()) for kind in ("B", "C", "D"))
            or bank["finite_endpoint_maxima"]["A"] != dict(paid=F(8), unpaid=F(0), total=F(8))):
        raise ValueError("The A control must pay5/23/28 with endpoint maximum8")
    if (bank["simultaneous_pair_census"]["A"]["compatible_pairs"] != 0
            or bank["simultaneous_pair_census"]["A"]["forced_pairs"] != N*(N-1)//2):
        raise ValueError("Three simple full-rank A cusps passed common-wall completion")
    masks = _masks("A")
    if any(sum(a != b and bool(masks[a] & masks[b]) for b in range(N)) != 8 for a in range(N)):
        raise ValueError("The complete A56 edge triangle eligibility must have eight marks")
    # Complete arithmetic coordinate fixture, not a feasible geometric model.
    fixture = shared_mixed_edges._fixture()
    names = [*fixture["variables"], "quad_atom2", "residual_atom2"]
    fixture = conic.model(names, [], (), fixture["metadata"])
    rows, tables = row_forms(fixture)
    finite, ideal, fs, ins = shared_mixed_edges._populations(fixture)
    if (fs, ins) != (N*N, N):
        raise ValueError("The incidence normalization fixture lost its units")
    ends = conic.form(**{finite["A", N]: F(2, N), finite["B", N]: F(1, N),
        finite["D", N]: F(2, N), finite["A", R]: F(1, N)})
    expected = {
        "total": conic.plus(conic.form(quad_ideal_corner=1, residual_ideal_corner=1,
            **{ideal["A", R]: -28}), conic.times(8, ends)),
        "paid": conic.plus(conic.form(quad_atom2=1, residual_atom2=1,
            **{ideal["A", R]: -5}), conic.times(8, ends)),
        "unpaid": conic.form(quad_ideal_corner=1, residual_ideal_corner=1,
            quad_atom2=-1, residual_atom2=-1, **{ideal["A", R]: -23})}
    if any(rows["simple_cusp_triangle_completion_A_"+mode] != expected[mode] for mode in BANKS):
        raise ValueError("The A56 incidence control has wrong coefficients or units")
    endpoint_checks = 0
    for kind in SPHERICAL:
        point = dict.fromkeys(names, F(0)); point[finite[kind, N]] = N
        for signature in SPHERICAL:
            if conic.value(tables["finite_endpoint_forms"][signature], point) != bank[
                    "finite_connected_rank57_deletions"][kind][signature]:
                raise ValueError("A connected finite endpoint count has wrong raw units")
            endpoint_checks += 1
        point = dict.fromkeys(names, F(0))
        point[finite[kind, R]], point[finite["A", 1]] = N, N
        if any(conic.value(tables["finite_endpoint_forms"][signature], point) != int(signature == kind)
               for signature in SPHERICAL):
            raise ValueError("The s56+A1 endpoint census has wrong multiplicity")
        endpoint_checks += 3
    child, details = extend(fixture)
    if (child["variables"] != fixture["variables"] or child["equations"] != fixture["equations"]
            or child["blocks"][:len(fixture["blocks"])] != fixture["blocks"]):
        raise ValueError("The completion fixture changed parent rows or coordinates")
    if _bindings() != before:
        raise ValueError("A completion source changed during local checks")
    return dict(status="SIMPLE_CUSP_TRIANGLE_COMPLETION_LOCAL_CHECKS_PASSED", source_bindings=before,
        own_affine_completions_checked=own_completions, native_labeled_relabelings_checked=relabeled_roots,
        connected_deletion_census=expected_deletions, native_tree_contact_labels_retained=[3, 4],
        all_nonempty_subsets=len(SUBSETS), all_three_weight_banks=True,
        A_simple_cusp_forced_pairs=1596, A_finite_endpoint_eligible_maximum=8,
        finite_endpoint_unit_checks=endpoint_checks, added_scalar_rows=details["added_scalar_rows"],
        added_coordinates=0, all_original_rows_and_coordinates_literally_retained=True,
        arithmetic_fixture_is_not_global_geometric_feasibility=True, accepted_bounds_changed=False)
