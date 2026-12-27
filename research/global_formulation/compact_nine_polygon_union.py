"""Literal union of the two marked-vertex compact nine-dimensional SDP branches."""

from copy import deepcopy

from . import conic
from .compact_nine_strict import RADIUS


DESCRIPTION = "research/global_formulation/compact_nine_polygon_union.md"


def build(flow, polygons, partitions):
    """The common source rows, variable identifiers, monomials and units must agree."""
    assert polygons["variables"]==flow["variables"]
    assert partitions["variables"]==[*flow["variables"],RADIUS]
    for model in (polygons,partitions):
        assert model["metadata"]["measure_mass_scales"]==flow["metadata"]["measure_mass_scales"]
        assert model["metadata"]["upper_dimension"]==model["metadata"]["threshold"]==9
        for key in ("equations","blocks"):
            assert model[key][:len(flow[key])]==flow[key]
        root_labels=flow["metadata"]["equality_labels"]
        assert model["metadata"]["equality_labels"][:len(root_labels)]==root_labels
        assert model["metadata"]["intrinsic_feature_coordinates"]==26
    old=flow["metadata"]["moment_coordinates"]
    assert polygons["metadata"]["moment_coordinates"]==old
    new=partitions["metadata"]["moment_coordinates"]
    assert set(new)==set(old)
    for measure in old:
        added=[[[RADIUS],RADIUS]] if measure=="marked_vertex" else []
        assert new[measure]==[*old[measure],*added]
    nc,ne=len(flow["blocks"]),len(flow["equations"])
    extra_blocks=polygons["blocks"][nc:]
    extra_rows=polygons["equations"][ne:]
    extra_labels=polygons["metadata"]["equality_labels"][ne:]
    new_blocks=partitions["blocks"][nc:]
    new_labels=partitions["metadata"]["equality_labels"][ne:]
    assert not {b["name"] for b in extra_blocks}&{b["name"] for b in new_blocks}
    assert not set(extra_labels)&set(new_labels)
    meta=deepcopy(partitions["metadata"])
    meta["actual_polytope_lift"]=DESCRIPTION
    meta["equality_labels"].extend(extra_labels)
    meta["uniform_strengthening_level"]=1+max(p["metadata"]["uniform_strengthening_level"] for p in (partitions,polygons))
    result=conic.model(partitions["variables"],[*partitions["blocks"],*extra_blocks],
                       [*partitions["equations"],*extra_rows],meta)
    assert result["blocks"][:len(partitions["blocks"])]==partitions["blocks"]
    assert result["equations"][:len(partitions["equations"])]==partitions["equations"]
    assert result["blocks"][:nc]+result["blocks"][len(partitions["blocks"]):]==polygons["blocks"]
    assert result["equations"][:ne]+result["equations"][len(partitions["equations"]):]==polygons["equations"]
    return result,dict(common_variables=len(flow["variables"]),parent_cones=len(partitions["blocks"]),
                       parent_equations=len(partitions["equations"]),polygon_parent_cones=len(polygons["blocks"]),
                       polygon_parent_equations=len(polygons["equations"]),new_cones=len(extra_blocks),
                       new_equations=len(extra_rows),both_complete_original_arrays_retained=True)
