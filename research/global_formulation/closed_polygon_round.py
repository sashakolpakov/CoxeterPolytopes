"""Simultaneously lift endpoint flag, Lambert, link-pair and core constraints.

Each constituent counts features of the same actual polytope normalized by
its number of two-faces. The additional coordinates in these inequalities
all belong to the registered parent. Thus the lifts agree identically and
their conjunction is valid without any independence assumption.
"""
from . import conic, polygon_edge_flags as flags, lambert_quad_capacity as lambert
from . import colored_link_pairs as links, finite_core_embeddings as core, marked_cusp_triangles as triangles
from . import all_triangle_core_embeddings as all_cores

SOURCES = tuple(sorted(set((*flags.SOURCES,*lambert.SOURCES,*links.SOURCES,*core.SOURCES,
    *triangles.SOURCES,*all_cores.SOURCES,"research/global_formulation/all_triangle_core_embeddings.py",
    "research/global_formulation/marked_cusp_triangles.py",
    "research/global_formulation/polygon_edge_flags.py",
    "research/global_formulation/lambert_quad_capacity.py",
    "research/global_formulation/colored_link_pairs.py",
    "research/global_formulation/finite_core_embeddings.py"))))


def local_checks():
    return dict(triangles=triangles.local_checks(),flags=flags.local_checks(),lambert=lambert.local_checks(),
                link_pairs=links.local_checks(),compact_core=core.local_checks(),all_cores=all_cores.local_checks())


def extend(parent,point):
    inherited = [b["name"] for b in parent["blocks"] if b["name"].startswith("cusp_triangle_directed_")]
    if inherited and len(inherited)!=33:
        raise ValueError("Incomplete directed triangle family on parent")
    with_triangles,tri = (parent,dict(inherited=len(inherited))) if inherited else triangles.extend(parent)
    flagged,a = flags.extend(with_triangles)
    curved,b = lambert.extend(flagged)
    linked,c = links.extend(parent,point)
    compact,d = core.extend(parent,point)
    all_triangles,e = all_cores.extend(parent,point)
    blocks = [*curved["blocks"]]
    meta = dict(curved["metadata"])
    for candidate in (linked,compact,all_triangles):
        if (candidate["variables"]!=parent["variables"] or candidate["equations"]!=parent["equations"]
            or candidate["blocks"][:len(parent["blocks"])]!=parent["blocks"]):
            raise ValueError("Pricing must append only scalar inequalities")
        blocks.extend(candidate["blocks"][len(parent["blocks"]):])
        for k,v in candidate["metadata"].items():
            if k not in parent["metadata"]:
                if k in meta:
                    raise ValueError("Ambiguous metadata for the joint extension")
                meta[k] = v
            elif v!=parent["metadata"][k]:
                raise ValueError("Scalar pricing changed parent semantics")
    child = conic.model(parent["variables"],blocks,parent["equations"],meta)
    return child,dict(triangles=tri,flags=a,lambert=b,link_pairs=c,compact_core=d,all_cores=e)


def verify_pricing(parent,point,details):
    # Both pricing functions depend on original type counts and deletion roles.
    # The intervening additions leave every one of these coordinates in place.
    links.verify_pricing(parent,point,details["link_pairs"])
    core.verify_pricing(parent,point,details["compact_core"])
    all_cores.verify_pricing(parent,point,details["all_cores"])
