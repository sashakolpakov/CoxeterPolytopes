"""Match triangle endpoint weights and right corners on the face's common support.

Use the parent's rank histogram and refine each high bin into its three
possible spherical types. Each triangle lies wholly in one bin. The
closed three-wall argument supplies one unit per triangle from its ideal
corners, its finite right corners or the classified private-rank finite
acute pairs. In each rank bin bound right-plus-acute supply by all its
finite corners minus the exact deficit of doubly marked giant pairs.
Allocate the one actual marginal of finite triangle right corners across
all bins. Taking the physical counts gives a simultaneous lift: each
triangle has at most one right corner, and ideal and right corners are
disjoint. No optimum or population-support hypothesis is used.
"""
from fractions import Fraction as F

from . import closed_triangle_white_bins as triangles, conic
from . import shared_white_face_histogram as hist, typed_white_face_histogram as typed
from .moments import Program

BANK = "closed_triangle_right_counts_by_white_rank"
SOURCES = tuple(sorted(set((*triangles.SOURCES,*typed.SOURCES,
    "research/global_formulation/finite_triangle_completions.py",
    "research/global_formulation/finite_triangle_pruned.py",
    "research/global_formulation/shared_white_face_histogram.py",
    "research/global_formulation/coupled_triangle_stars.py"))))


def extend(parent):
    child, types = typed.extend(parent)
    unrestricted, acute = triangles._forms(child)
    p, names, rights = Program(), [], {}
    for h in hist.BINS:
        tag = f"{BANK}_{h}"
        T = triangles._bin_role(h,"triangles")
        I = triangles._bin_role(h,"triangle_ideal_corner")
        if h != hist.BINS[-1]:
            name = tag+"_right"
            names.append(name)
            rights[name] = F(1)
            allocated = {name:F(1)}
        else:
            allocated = conic.plus({"triangle_right_corner":F(1)},conic.times(-1,rights))
        p.ge(tag+"_right_nonnegative",allocated)
        p.ge(tag+"_one_right_per_triangle",conic.plus({T:F(1)},conic.times(-1,allocated)))
        p.ge(tag+"_right_is_finite",conic.plus({T:F(3),I:F(-1)},conic.times(-1,allocated)))
        p.ge(tag+"_all_finite_corners",unrestricted[h])
        p.ge(tag+"_acute_ideal_right",conic.plus(allocated,acute[h]))
    meta = child["metadata"]
    details = dict(shared_right_allowance="one original triangle_right_corner marginal over every rank subset",
                   bins=hist.BINS,typed_histogram=types,right_coordinates=len(names))
    meta = dict(meta,**{BANK:details},moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in names]},
                measure_mass_scales={**meta["measure_mass_scales"],BANK:1})
    return conic.model([*child["variables"],*names],[*child["blocks"],*p.blocks],child["equations"],meta),details


def local_checks():
    return dict(closed_endpoints=triangles.local_checks(),typed_support=typed.local_checks())
