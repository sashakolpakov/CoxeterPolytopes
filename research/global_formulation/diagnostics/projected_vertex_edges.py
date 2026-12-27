"""Exact source-bound local regressions for projected adjacency columns.

The coordinating monitored process owns execution. No global feasibility
or geometric realizability follows from these connected-type checks.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import prod
from pathlib import Path

from .. import data, vertices
from ..moments import dimension_domain
from ..polynomial import as_poly, var
from ..projected_vertices import direct_columns

ROOT = Path(__file__).resolve().parents[3]
SOURCES = (
    "research/global_formulation/diagnostics/projected_vertex_edges.py",
    "research/global_formulation/projected_vertices.py",
    "research/global_formulation/data.py", "research/global_formulation/vertices.py",
    "research/global_formulation/moments.py", "research/global_formulation/polynomial.py",
    "research/global_formulation/conic.py", "research/global_formulation/strengthening.py",
    data.LITERAL,
)


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _value(polynomial, point):
    return sum((c*prod((point[v] for v in m), start=F(1))
                for m, c in as_poly(polynomial).items()), F(0))


def _substitute(polynomial, values):
    answer = as_poly(0)
    for monomial, coefficient in polynomial.items():
        term = as_poly(coefficient)
        for name in monomial:
            term *= values[name]
        answer += term
    return answer


def _domain(affine):
    domain = dimension_domain("direct_edge_population", 57)
    vertices.counters(domain, data.affine_types() if affine else data.finite_types())
    if affine:
        for kind in ("A", "B", "C", "D"):
            vertices.tail(domain, kind, data.AFFINE_MINIMUM, reciprocal=True)
    else:
        for kind, (minimum, _) in data.FINITE_TAIL.items():
            vertices.tail(domain, kind, minimum)
    return domain


def _population(domain, components, *, affine, n=57):
    point = dict.fromkeys(domain.variables, F(0))
    point.update(t=F(1, n), e=F(n == 58))
    fixed = set(data.affine_types() if affine else data.finite_types())
    for (kind, rank), count in Counter(components).items():
        if (kind, rank) in fixed:
            point[f"u_{kind}{rank}"] += F(count, n)
            continue
        families = ("A", "B", "C", "D") if affine else ("A", "B", "D")
        if kind not in families:
            raise ValueError("Uncovered component family")
        minimum = data.AFFINE_MINIMUM if affine else data.FINITE_TAIL[kind][0]
        if rank < minimum:
            raise ValueError("Uncovered component rank")
        prefix = f"tail_{kind}_"
        for suffix, value in (("count", F(count, n)), ("rank", F(count*rank, n)),
                ("square", F(count*rank*rank, n*n)), ("cube", F(count*rank**3, n**3))):
            point[prefix+suffix] += value
        if affine:
            point[prefix+"reciprocal"] += F(count, n*(rank+1))
    return point


def _edges(kind, rank, affine):
    graph = data.graph(kind, rank, affine)
    if any(i not in graph[j] for i, row in enumerate(graph) for j in row):
        raise ValueError("Nonsymmetric connected graph")
    return sum(map(len, graph))//2


def _population_check(polynomial, domain, components, *, affine):
    n = 57
    if sum(rank for _, rank in components) != n-int(affine):
        raise ValueError("Wrong mixed population rank")
    point = _population(domain, components, affine=affine, n=n)
    if affine:
        vertices_count = prod(rank+1 for _, rank in components)
        raw = sum((F(vertices_count*_edges(kind, rank, True), rank+1)
                   for kind, rank in components), F(0))
        units = vertices_count*n*n
    else:
        vertices_count = None
        raw = F(sum(_edges(kind, rank, False) for kind, rank in components))
        units = n**4
    if raw.denominator != 1 or units*_value(polynomial, point) != raw:
        raise ValueError("Original-adjacency population units failed")
    return dict(affine=affine,
        component_multiplicities=[[kind, rank, count] for (kind, rank), count in sorted(Counter(components).items())],
        raw_original_adjacent_corners=str(raw), units=str(units),
        product_link_vertices=None if vertices_count is None else str(vertices_count))


def check():
    """Return concise proof counts after every exact local regression passes."""
    before = _bindings()
    if before[data.LITERAL] != data.LITERAL_SHA256:
        raise ValueError("The retained literal source hash differs")
    finite_domain, ideal_domain = _domain(False), _domain(True)
    finite, ideal = direct_columns(finite_domain)
    source = data.literal_module()
    counts = dict(finite_types=0, affine_types=0,
        finite_edges_with_unit_ordinary_weight=0, affine_edges_with_atom2_features=0)
    for affine, types, domain, polynomial in (
            (False, data.finite_types(), finite_domain, finite),
            (True, data.affine_types(), ideal_domain, ideal)):
        for kind, rank in types:
            total = 56 if affine else 57
            components = [(kind, rank)]+[("A", 1)]*(total-rank)
            _population_check(polynomial, domain, components, affine=affine)
            counts["affine_types" if affine else "finite_types"] += 1
            graph = data.graph(kind, rank, affine)
            expected = rank+1 if affine and kind == "A" and rank >= 2 else rank-int(not affine)
            if _edges(kind, rank, affine) != expected:
                raise ValueError("Stored connected-type edge count failed")
            for i, row in enumerate(graph):
                for j in sorted(row):
                    if i >= j:
                        continue
                    weight = (source.affine_weight(kind, rank+1, i, j) if affine else
                              source.finite_same_weight((kind, rank), i, j))
                    if weight != 1:
                        raise ValueError("A direct corner lacks unit ordinary weight")
                    key = "affine_edges_with_atom2_features" if affine else "finite_edges_with_unit_ordinary_weight"
                    counts[key] += 1
    if tuple(data.atoms()[2]) != (F(1), F(0), F(1))+(F(0),)*23:
        raise ValueError("The ideal unit atom changed")
    if min(data.SAME_DISTANCE) <= 1:
        raise ValueError("A contextual same-component mark may lie on an edge")

    # Complete symbolic tail identities; z denotes 1/(r+1). The affine
    # tree identity is checked modulo that exact reciprocal relation.
    t, r, z = var("t"), var("r"), var("z")
    symbolic = 0
    for kind in ("A", "B", "D"):
        values = {name: as_poly(0) for name in finite.support}
        values.update(t=t, u_A1=1-r*t)
        values[f"tail_{kind}_count"] = t
        if _substitute(finite, values) != (r-1)*t**4:
            raise ValueError("Finite long-family polynomial identity failed")
        symbolic += 1
    for kind in ("A", "B", "C", "D"):
        values = {name: as_poly(0) for name in ideal.support}
        values["t"], values[f"tail_{kind}_count"] = t, t
        if kind != "A":
            values[f"tail_{kind}_reciprocal"] = t*z
        column = _substitute(ideal, values)
        expected = t*t if kind == "A" else t*t*(1-z)
        if column != expected:
            raise ValueError("Affine long-family polynomial identity failed")
        if kind != "A" and (r+1)*column-r*t*t != t*t*(1-(r+1)*z):
            raise ValueError("Affine reciprocal identity failed")
        symbolic += 1
    long_graph_checks = 0
    for affine, families in ((False, ("A", "B", "D")), (True, ("A", "B", "C", "D"))):
        for kind in families:
            minimum = data.AFFINE_MINIMUM if affine else data.FINITE_TAIL[kind][0]
            for rank in (minimum, minimum+1, 57, 113):
                expected = rank+1 if affine and kind == "A" else rank-int(not affine)
                if _edges(kind, rank, affine) != expected:
                    raise ValueError("Long-family graph regression failed")
                long_graph_checks += 1

    finite_cases = (
        [("A", 1)]*57,
        [("D", 17), ("D", 17), ("D", 23)],
        [("A", 21), ("B", 7), ("D", 4), ("E", 6), ("F", 4), ("H", 3), ("I", 2), ("A", 10)],
        [("B", 21), ("D", 22), ("A", 14)],
        [("D", 28), ("A", 29)],
    )
    ideal_cases = (
        [("A", 1)]*56,
        [("A", 25), ("B", 3), ("C", 2), ("D", 4), ("E", 6), ("F", 4), ("G", 2), ("A", 10)],
        [("A", 25), ("B", 31)],
        [("C", 25), ("D", 31)],
        [("E", 8), ("E", 7), ("E", 6), ("F", 4), ("G", 2), ("B", 3), ("C", 2), ("D", 4), ("A", 20)],
    )
    mixed = [_population_check(finite, finite_domain, components, affine=False) for components in finite_cases]
    mixed += [_population_check(ideal, ideal_domain, components, affine=True) for components in ideal_cases]
    if _bindings() != before:
        raise ValueError("A bound source changed during the local regression")
    return dict(schema="coxeter-projected-vertex-direct-edge-regression-v1",
        status="EXACT_LOCAL_DIRECT_COLUMN_REGRESSIONS_PASS", dimension=57,
        stored_type_and_edge_counts=counts,
        unbounded_family_polynomial_identities_checked=symbolic,
        long_family_graph_regressions_checked=long_graph_checks,
        mixed_finite_populations_checked=len(finite_cases),
        mixed_ideal_populations_checked=len(ideal_cases), mixed_population_units=mixed,
        uniform_proof_scope="Spherical trees; affine A1 edge, affine A_r cycles for r>=2, other affine trees; exact reciprocal 1/(r+1).",
        all_checked_direct_corner_tables_unit=True, all_other_ideal_intrinsic_features_zero=True,
        global_feasibility_checked=False, actual_realizability_claimed=False,
        global_bound_changed=False, source_bindings=before)
