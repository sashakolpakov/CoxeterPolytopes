"""Use the same rank-resolved face and edge data in four compatibility tests.

The uniform actual-polytope maps are those of the medium maximum histogram,
regular payments, tetrahedral implications and PSD directions. Each uses
the inherited face/vertex registries. A source point selects valid scalar
tests; every accepted test applies to the complete dimension-57 domain.
"""
from . import conic, face_rank_regular as regular, finite_triangle_direction_psd as psd
from . import medium_white_face_histogram as medium, tetrahedral_triangle_closure as tetra
from . import pruned_triangle_component_support as private

MODULES = (private,medium,regular,tetra,psd)
SOURCES = tuple(sorted({"research/global_formulation/common_face_and_three_face.py",
                         *(s for mod in MODULES for s in mod.SOURCES)}))


def local_checks():
    return {m.BANK:m.local_checks() for m in MODULES}


def extend(parent,point):
    out,details = parent,{}
    for m in MODULES:
        out,details[m.BANK] = m.extend(out,point)
    return out,details


def verify_pricing(parent,point,details):
    private.verify_pricing(parent,point,details[private.BANK])
    medium.verify_pricing(parent,point,details[medium.BANK])
    finite,_,sf,_ = tetra.mixed._populations(parent)
    for choice in details[tetra.BANK]["choices"]:
        row,count = tetra._row(finite,sf/tetra.N**3,frozenset(choice["arm_bins"]),frozenset(choice["base_bins"]))
        if count!=choice["native_triples_across_types"] or conic.value(row,point)!=choice["original_unit_slack"]:
            raise ValueError("Triangle triple pricing failed original-coordinate replay")
    for record in details[psd.BANK]["rows"]:
        row,vectors = psd._row(finite,sf/tetra.N**3,frozenset(record["arms"]),frozenset(record["bases"]),point,
                               not record["reference"])
        if vectors!=record["native_vectors"] or conic.value(row,point)!=record["source_slack"]:
            raise ValueError("PSD pricing failed original-coordinate replay")
