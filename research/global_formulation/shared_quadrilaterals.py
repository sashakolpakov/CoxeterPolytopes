"""Shared supports, edge transitions and marked pairs on the same polygons.

Lift each actual polytope using the parent normalization by the number of
two-faces. The first two modules only introduce scalar inequalities on the
old counts. Missing-unit allocations are made on those same quadrilaterals.
The marked-pair bounds are priced at the original parent solution and are
replayed exactly for every spherical type, independent of that solution.
"""
from . import compact_quad_gram as rooted, finite_quad_core_capacity as connected
from . import shared_quad_coupon as coupon

SOURCES=tuple(sorted(set((*rooted.SOURCES,*connected.SOURCES,*coupon.SOURCES,
    "research/global_formulation/compact_quad_gram.py",
    "research/global_formulation/finite_quad_core_capacity.py",
    "research/global_formulation/shared_quad_coupon.py"))))


def local_checks():
    return dict(rooted=rooted.local_checks(),connected=connected.local_checks(),coupons=coupon.local_checks())


def extend(parent,point):
    priced,a=rooted.extend(parent,point)
    restricted,b=connected.extend(priced)
    child,c=coupon.extend(restricted)
    return child,dict(rooted=a,connected=b,coupons=c)


def verify_pricing(parent,point,details):
    return rooted.verify_pricing(parent,point,details["rooted"])
