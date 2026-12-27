"""Identify mixed-edge flags at both ends with the flags of actual polygons.

Apply the finite-vertex and cusp-link counting identities to the same
per-two-face census. Each edge and polygon of an actual polytope supplies
the two collections of rows simultaneously. Both constituent modules
specify the complete type ranges and normalization.
"""
from . import finite_edge_triangle_flags as finite, quad_shared_wall_cuts as ideal

SOURCES = tuple(sorted(set((*finite.SOURCES,*ideal.SOURCES,
    "research/global_formulation/finite_edge_triangle_flags.py",
    "research/global_formulation/quad_shared_wall_cuts.py"))))


def local_checks():
    return dict(finite=finite.local_checks(), ideal=ideal.local_checks())


def extend(parent):
    first, finite_details = finite.extend(parent)
    child, ideal_details = ideal.extend(first)
    return child, dict(finite=finite_details, ideal=ideal_details)
