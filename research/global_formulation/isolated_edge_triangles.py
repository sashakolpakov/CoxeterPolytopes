"""Triangle directions on finite ends, including two-right-end exclusion.

An isolated spherical A1 node gives a right corner against every other
native direction. If both finite endpoints of e delete A1, every polygon
on e has two right angles at the ends of e and cannot be a triangle.
If U counts nonisolated finite ends of finite--finite edges, at most U
such edges carry any triangle. Each carries at most seven compact or
eight arbitrary triangles by the simplex-edge bound.

More precisely, on a finite end deleting i in a rank-r tree T, a finite
nonright corner pairs i with one of the r-1 other nodes of T. On finite--
finite edges this gives at most min(r-1,7) compact nonright triangles
and min(r-1,8) nonright triangles. A compact triangle has two FF ends
at each of its nonright corners; a one-ideal triangle has one FF end at
each nonright finite corner. The bounds subtract the relevant mixed-end
roles from the original full finite populations.

At a mixed finite end each component of T-i is contained in one affine
factor of the opposite cusp after its deletions. The mixed-edge simplex
bound allows at most eight triangles on the nodes of any one such
component. Thus nonright triangle incidences at this end are bounded by
c(i)=sum min(8,s) over the component ranks s of T-i. This is at most 16:
when i has degree <=2 there are at most two parts; the D trivalent-node
deletion has two rank-one parts, and the exceptional E trees have rank
at most eight. A one-ideal triangle uses one mixed side at each finite
corner and a two-ideal triangle uses two. Right triangles at the finite
end instead vary spectator components, each capped by min(8,s). All
counts use the parent's physical mixed-edge and f2 normalization.
"""
from fractions import Fraction as F
from functools import cache
from itertools import product

from . import conic, polygon_vertex_status as status, triangle_edge_simplexes as edge


BANK="isolated_edge_triangles"
N,T=edge.N,edge.T
SOURCES=tuple(sorted({*edge.SOURCES,*status.SOURCES,"research/global_formulation/isolated_edge_triangles.py",
                      "research/global_formulation/polygon_vertex_status.py"}))


def _right(j):
    mixed_sides=0 if j==0 else 2
    return status._role_name("triangle",j,mixed_sides,"right")


@cache
def _costs(t):
    result=[]
    for j,(parts,multiplicity) in enumerate(edge.transport._profiles(t,False)):
        c=sum(min(8,s) for _,s in parts)
        if c>16:
            raise ValueError("Native spherical deletion exceeds its mixed nonright bound")
        result.append((edge.transport._name(False,t,j),c,multiplicity))
    return result


def row_forms(parent):
    finite,_,sf,_=edge.mixed._populations(parent)
    unit=sf/N**3
    M={edge.transport.MASS:F(1)}
    total={slot:unit*r for (_,r),slot in finite.items() if r>1}
    removed={name:F(-1) for t in finite if t[1]>1 for name,_,_ in _costs(t)}
    iso_roles=_costs(("A",1))
    if len(iso_roles)!=1 or iso_roles[0][2]!=1:
        raise ValueError("Expected a unique deletion role at an isolated A1")
    u=conic.plus(total,conic.times(-1,M),{iso_roles[0][0]:F(1)})
    debited=conic.plus(total,removed)
    compact={T[0]:F(3)}
    finite_all={T[0]:F(3), T[1]:F(1)}
    out={}
    for label,cap in (("carrier",u),("role_debit",debited),("native",total)):
        for tag,targets,bound in (("compact",compact,7),("all",finite_all,8)):
            out[f"{label}_{tag}"]=conic.plus(conic.times(bound,cap),conic.times(-1,targets))
    rr=[_right(k) for k in range(3)]
    ff_compact={T[0]:F(6),rr[0]:F(-2)}
    ff_all=conic.plus(ff_compact,{T[1]:F(2),rr[1]:F(-1)})
    for bound,tag,target in ((7,"compact",ff_compact),(8,"all",ff_all)):
        native={slot:unit*t[1]*min(t[1]-1,bound) for t,slot in finite.items() if t[1]>1}
        debit={name:-F(min(t[1]-1,bound)) for t in finite if t[1]>1 for name,_,_ in _costs(t)}
        out["ff_rank_"+tag]=conic.plus(native,debit,conic.times(-1,target))
        out["ff_rank_native_"+tag]=conic.plus(native,conic.times(-1,target))
        # An original-coordinate projected debit. Each finite end of
        # rank r has known cost v=min(bound,r-1). For mixed ends, a
        # lower bound is h*M minus the deficit over ALL finite ends.
        for h in (3,5,bound):
            slack={slot:unit*t[1]*max(0,h-min(t[1]-1,bound)) for t,slot in finite.items()}
            out[f"ff_low_rank_debit_{tag}_{h}"]=conic.plus(native,slack,conic.times(-h,M),
                                                            conic.times(-1,target))
    mixed_acute={T[1]:F(2),T[2]:F(2),rr[1]:F(-1),rr[2]:F(-2)}
    mixed_right={rr[1]:F(1),rr[2]:F(2)}
    acute_cap={name:F(c) for t in finite for name,c,_ in _costs(t) if c}
    right_cap={edge.transport._spectator(t):F(min(t[1],8)) for t in finite if t[1]<N}
    for label,cap,target in (("acute",acute_cap,mixed_acute),("right",right_cap,mixed_right),
                             ("all",conic.plus(acute_cap,right_cap),conic.plus(mixed_acute,mixed_right))):
        out["mixed_roles_"+label]=conic.plus(cap,conic.times(-1,target))
    for h in (0,4,8,10,12,14,16):
        rebate={slot:unit*sum(m*max(0,c-h) for _,c,m in _costs(t)) for t,slot in finite.items()}
        out[f"mixed_native_acute_{h}"]=conic.plus(conic.times(h,M),rebate,conic.times(-1,mixed_acute))
    for name,add_acute,target in (("right",False,mixed_right),
                                  ("all",True,conic.plus(mixed_right,mixed_acute))):
        for h in (16,24,32,40,48,56):
            # At a selected finite end at most n-r right partners lie
            # outside its native component, regardless of cusp grouping.
            rebate={slot:unit*sum(m*max(0,N-t[1]+add_acute*c-h) for _,c,m in _costs(t))
                    for t,slot in finite.items()}
            out[f"mixed_native_{name}_{h}"]=conic.plus(conic.times(h,M),rebate,conic.times(-1,target))
    return out


def local_checks():
    for statuses in product((0,1),repeat=3):
        j=sum(statuses)
        for right in (None,*(k for k in range(3) if not statuses[k])):
            ff=fi=0
            for k in range(3):
                if k!=right and not statuses[k]:
                    for l in range(3):
                        if l!=k:
                            if statuses[l]:
                                fi+=1
                            else:
                                ff+=1
            nr=3-j-int(right is not None)
            if ff!=(2-j)*nr or fi!=j*nr:
                raise ValueError("Finite triangle end incidence changed")
    maximum=max(c for t in edge.mixed._types(False) for _,c,_ in _costs(t))
    if maximum!=16 or _costs(("A",1))[0][1]!=0:
        raise ValueError("Complete finite-deletion mixed cap changed")
    return dict(complete_finite_types=len(edge.mixed._types(False)),maximum_mixed_acute_triangles=maximum,
                isolated_finite_direction_capacity=0,all_triangle_statuses_checked=True)
