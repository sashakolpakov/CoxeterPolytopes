"""Induced forbidden bond patterns yield linear inequalities on joint wall flags.

For a fixed ordered selection of k walls, let E be the edges of a forbidden
pattern, z the total flag mass, and x_ij the mass with a negative projected
Gram bond ij on these same flags. Each Boolean flag differs from the
forbidden assignment in at least one pair. Summation gives

    (|E| - 1) z - sum_{ij in E} x_ij + sum_{ij outside E} x_ij >= 0.

The k wall identities and the original supporting diagram must be shared
throughout each flag. The formula is valid on the infinite ambient dimension
tail by the native classification in tail_visible_obstructions. It requires
the relevant same-flag marginals in a model. Further multiplication by a
shared nonnegative flag weight preserves it. A variable for a forbidden
event also has zero mass.
"""
from functools import cache

from . import tail_visible_obstructions as shapes


SOURCES = tuple(sorted({*shapes.SOURCES, "research/global_formulation/tail_graph_pattern_rows.py"}))
SCOPES = ("general", "simple", "spherical")


@cache
def _allows(d, code, scope):
    labels = shapes.classify(d, code)
    if scope == "spherical":
        return all(t == "spherical" for t in labels)
    if scope == "simple":
        return shapes.possible_simple_flag(d, code)
    if scope == "general":
        return "forbidden" not in labels
    raise ValueError("Unknown graph flag scope")


def allowed(d, mask, scope):
    return _allows(d, shapes.canonical(d, mask), scope)


def _delete(d, mask, v):
    retained = [w for w in range(d) if w != v]
    return sum(bit for i, j, bit in shapes._pairs(d-1)
               if mask & shapes.edge(retained[i], retained[j]))


def mismatch_row(d, mask, scope="general"):
    """Coefficients of z and of the strictly negative Gram-bond marginals."""
    if allowed(d, mask, scope):
        raise ValueError("A necessary local classification admits this graph")
    row = {"flag_mass": mask.bit_count()-1}
    for i, j, bit in shapes._pairs(d):
        row[f"bond_{i}_{j}"] = -1 if mask & bit else 1
    return row


def minimal_obstructions(max_order=6, scope="general"):
    """Enumerate every vertex-minimal induced obstruction through max_order.

    Each of the three classes is closed under induced subgraphs. A simple
    ideal full trace has spherical proper induced subgraphs. For a general
    trace apply the deletion lemma to each affine factor separately.
    """
    if not 2 <= max_order <= 7 or scope not in SCOPES:
        raise ValueError("Expected two to seven walls and a recognized flag scope")
    admissible = {0}
    result = {}
    for d in range(2, max_order+1):
        last = (d-1)*(d-2)//2
        candidates = {shapes.canonical(d, base | (sides << last))
                      for base in admissible for sides in range(1 << (d-1))}
        accepted = {code for code in candidates if allowed(d, code, scope)}
        minimal = [code for code in sorted(candidates-accepted)
                   if all(shapes.canonical(d-1, _delete(d, code, v)) in admissible for v in range(d))]
        result[d] = minimal
        admissible = accepted
    return result


def _row_at(d, row, mask):
    return row["flag_mass"] + sum(row[f"bond_{i}_{j}"] for i, j, bit in shapes._pairs(d) if mask & bit)


def local_checks():
    catalogue = {scope: minimal_obstructions(6, scope) for scope in SCOPES}
    diamond = (1 << 6)-1-shapes.edge(2, 3)
    if catalogue["general"][4] != [shapes.canonical(4, diamond)]:
        raise ValueError("Diamond should be the unique four-wall general obstruction")
    pentaclique = (1 << 10)-1
    if shapes.canonical(5, pentaclique) not in catalogue["general"][5]:
        raise ValueError("The five-clique must be a minimal universal obstruction")
    checks = 0
    for scope, by_size in catalogue.items():
        for d, codes in by_size.items():
            for code in codes:
                row = mismatch_row(d, code, scope)
                if _row_at(d, row, code) != -1:
                    raise ValueError("The pattern cut failed to exclude its Boolean flag")
                for _, _, bit in shapes._pairs(d):
                    if _row_at(d, row, code ^ bit) != 0:
                        raise ValueError("The pattern cut misclassified a one-bond neighbor")
                checks += 1
    return dict(minimal_obstruction_codes=catalogue, scope_order_counts={
        name: {k: len(v) for k, v in cat.items()} for name, cat in catalogue.items()},
        generated_rows_checked=checks, diamond=mismatch_row(4, diamond))
