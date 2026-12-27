"""Combine whole-edge matching with transport of the same three whites around a face.

At a finite corner the native forest, its deletion along a side, the common
two-face supports and the polygon all come from the same actual incidence.
Both families use those original occupations in units per two-face.
"""
from . import conic, finite_right_edge_forest as edges, tagged_bridge_transport as tags
from . import three_white_transport as small_tags
from . import polygon_payment_words as words
from . import white_rank_payment as ranks
from . import typed_bridge_pricing as split


SOURCES = tuple(sorted(set((*edges.SOURCES, *tags.SOURCES, *small_tags.SOURCES, *words.SOURCES, *ranks.SOURCES, *split.SOURCES,
    "research/global_formulation/polygon_payment_words.py",
    "research/global_formulation/finite_quad_core_capacity.py",
    "research/global_formulation/mixed_edge_forest_transport.py"))))


def local_checks():
    return dict(shared_edge=edges.local_checks(), tagged_face=tags.local_checks(),
                three_white=small_tags.local_checks(), polygon_words=words.local_checks(),
                white_rank=ranks.local_checks(), typed_splits=split.local_checks())


def extend(parent, point):
    with_edges, edge_details = edges.extend(parent, point)
    with_tags, tag_details = tags.extend(with_edges, point)
    child, small_details = small_tags.extend(with_tags, point)
    categorical, word_details = words.extend(parent, point)
    child = merge_rows(parent, child, categorical)
    by_rank, rank_details = ranks.extend(parent, point)
    child = merge_rows(parent, child, by_rank)
    by_split, split_details = split.extend(parent, point)
    child = merge_rows(parent, child, by_split)
    return child, dict(shared_edge=edge_details, tagged_face=tag_details, three_white=small_details,
                       polygon_words=word_details, white_rank=rank_details, typed_splits=split_details)


def merge_rows(parent, child, priced):
    if priced is parent:
        return child
    prefix = len(parent["blocks"])
    if (priced["variables"] != parent["variables"] or priced["equations"] != parent["equations"]
            or priced["blocks"][:prefix] != parent["blocks"]):
        raise ValueError("A separately priced family changed the source coordinates")
    metadata = dict(child["metadata"])
    for name, value in priced["metadata"].items():
        if name in parent["metadata"] and value == parent["metadata"][name]:
            continue
        if name in metadata:
            raise ValueError("Separate geometric families assigned incompatible metadata")
        metadata[name] = value
    return conic.model(parent["variables"], [*child["blocks"], *priced["blocks"][prefix:]],
                       parent["equations"], metadata)


def verify_pricing(parent, point, details):
    edges.verify_pricing(parent, point, details["shared_edge"])
    words.verify_pricing(parent, point, details["polygon_words"])
    ranks.verify_pricing(parent, point, details["white_rank"])
    split.verify_pricing(parent, point, details["typed_splits"])
    # The only adaptive tag choice is a union of disjoint ranks. Recompute
    # it from the original marginals, which the edge rows preserve exactly.
    with_tags, expected = tags.extend(parent, point)
    if conic.plain(expected) != conic.plain(details["tagged_face"]):
        raise ValueError("Priced union of white-component ranks changed on replay")
    _, expected = small_tags.extend(with_tags, point)
    if conic.plain(expected) != conic.plain(details["three_white"]):
        raise ValueError("Rank-three exceptional-edge choices changed on replay")
