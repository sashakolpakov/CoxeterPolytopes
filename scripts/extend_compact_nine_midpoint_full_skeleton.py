"""Certify exact finite subdivisions covering all 164 edges in the polar-capped D9 middle."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

from flint import arb,ctx
from check_conway_nine_entire_one_skeleton import minimum
from extend_compact_nine_midpoint_polar_caps import (
    amplitude,digest,geometry,initial_common,matched_scales)
from solve_compact_distance_lp import ROOT,inherited_lock


def residual_off_edges(geom,ts,earlier):
    if earlier is None:
        return None
    ids=earlier["base_vertices"]
    weights=earlier["weights_on_unit_vertices"]
    active,cs=geom["active"],geom["cs"]
    wall=earlier["active_nonbridge_wall"]
    assert wall!=geom["side"] and all(wall in active[i] for i in ids)
    # Perturb strictly away from the entire one-skeleton within an old end-free facet.
    h=next(j for j in range(len(cs)) if j not in ids and wall in active[j]
           and len(set.intersection(*(active[i] for i in [*ids,j])))<7)
    vertices=[*ids,h]
    factor=1
    while True:
        masses=[w*factor for w in weights]+[1]
        norm=sum(u*v*cs[i][j] for i,u in zip(vertices,masses)
                 for j,v in zip(vertices,masses)).sqrt()
        cap_gap=min((t*sum(u*cs[i][k] for i,u in zip(vertices,masses))/norm
                     -amplitude(t)).lower() for k,t in enumerate(ts))
        if cap_gap>0:break
        factor*=2
    bh=[(sum(u*geom["beta"][i] for i,u in zip(vertices,masses) if b not in active[i])/norm).asinh().lower()
        for b in range(11)]
    assert all(max(bh[b] for b in active[i]&active[j])>0 for i,j in geom["edges"])
    return bh,dict(weights_on_unit_vertices=list(zip(vertices,masses)),active_nonbridge_facet=wall,
                   minimum_old_polar_slack=str(cap_gap),minimum_old_end_slack=earlier["minimum_strict_end_slack"])


def allocate(geom,ts,contacts,escape):
    cs,active=geom["cs"],geom["active"]
    radii=[(1/t).asinh() for t in ts]
    gaps=[]
    for i,j in geom["edges"]:
        if (i,j) in contacts:
            assert cs[i][j].acosh()<radii[i]+radii[j]
            continue
        C=cs[i][j]
        L=C.acosh()
        lo,hi=radii[i],L-radii[j]
        assert 0<lo and lo<hi and hi<L
        si,sj=active[i],active[j]
        support=si & sj
        sh=(C*C-1).sqrt()
        def along(a,b):
            return minimum(a,(b-C*a)/sh,lo,hi)
        db={}
        for v in set(range(11))-support:
            # Every normalized positive interpolation of these endpoint lower
            # heights is a lower bound for the actual height along the edge.
            aa=arb(0) if v in si else geom["beta"][i]
            bb=arb(0) if v in sj else geom["beta"][j]
            lower=along(aa,bb)
            assert lower>0
            db[v]=lower.asinh().lower()
        limits={"nonincident_belt":min(db.values())}
        if escape is not None:
            limits["explicit_residual"]=max(escape[0][b] for b in support)
        end=[]
        for u,k in enumerate(geom["k"]):
            sc=(k*k-1).sqrt()
            R=(1/sc).asinh()
            best=max((geom["kappa"][b][u]/sc).asinh().lower() for b in support if b!=geom["side"])
            end.append((best-R).lower())
        limits["old_end_balls"]=min(end)
        extra=[]
        for h in range(len(ts)):
            if h in (i,j):continue
            assert support-active[h]
            far=along(cs[i][h],cs[j][h])
            lb=geom["beta"][h].asinh().lower()
            if far>1:
                lb=max(lb,far.acosh().lower())
            extra.append((lb-radii[h]).lower())
        limits["other_vertex_caps"]=min(extra)
        center_lower=max(arb(1),along(geom["cox"][i],geom["cox"][j]))
        assert all(x>0 for x in limits.values())
        gaps.append(dict(edge=(i,j),L=L,db=db,support=support,limits=limits,
                         midpoint_cosh_lower=center_lower))
    for a,b in combinations(gaps,2):
        sa,sb=a["support"],b["support"]
        assert sa!=sb
        d=max([a["db"][i] for i in sb-sa]+[b["db"][i] for i in sa-sb])
        assert d>0
        for gap in (a,b):
            limits=gap["limits"]
            limits["other_trimmed_edges"]=min(limits.get("other_trimmed_edges",d/2),d/2)
    return gaps


def certify(gap,ts,speed):
    i,j=gap["edge"];L=gap["L"]
    limit=min(gap["limits"].values())
    S=1
    while True:
        s=arb(S)
        rad=(1/s).asinh()
        if rad<limit and s*gap["midpoint_cosh_lower"]>amplitude(s)*speed:
            break
        S*=2
    def distances(x):
        s=arb(x)
        e=[(amplitude(s)*amplitude(ts[h])/(s*ts[h])).acosh() for h in (i,j)]
        step=(1+1/(s*s)).acosh()
        return e[0]+e[1],step
    old,step=distances(S)
    def fits(k):
        return old+(k-1)*step>L
    high=2
    while not fits(high):
        high*=2
    low=1
    while high>low+1:
        mid=(low+high)//2
        if fits(mid):high=mid
        else:low=mid
    # high >= 2, guaranteeing an internal step when quoting consecutive pairs.
    n=high
    # The contact functions decrease continuously to R_i,R_j and zero.
    # Record a finite bracket for the unique common scale of this chain.
    U=2*S
    while True:
        later,sl=distances(U)
        if later+(n-1)*sl<L:break
        U*=2
    return dict(edge=[i,j],interior_sites_per_sign=n,lower_scale=S,upper_scale=U,
                root_equation="l_i(s)+l_j(s)+(n-1) lambda(s)=edge length",
                minimum_radius_clearance_limit=str(limit),
                limiting_test=min(gap["limits"],key=gap["limits"].get))


def main():
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--bridge",type=Path,default="results/compact_nine_midpoint_bridge_20261226.json")
    parser.add_argument("--polar",type=Path,default="results/compact_nine_midpoint_polar_caps_20261226.json")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    parent,polar,out=[(ROOT/p).resolve() for p in (args.bridge,args.polar,args.out)]
    assert __debug__ and out.is_relative_to(ROOT/"results") and not out.exists()
    ctx.prec=512
    old=json.loads(polar.read_bytes())
    for name,value in old["source_sha256"].items():
        assert value==digest(ROOT/name)
    assert old["source_sha256"][parent.relative_to(ROOT).as_posix()]==digest(parent)
    geom=geometry(json.loads(parent.read_bytes()))
    c,contacts,_=initial_common(geom)
    ts=[c]*len(geom["cs"])
    if old["winner"]=="matched":
        ts,contacts,_=matched_scales(geom,c)
    else:
        assert old["winner"]=="common"
    chosen=old[old["winner"]]
    assert chosen["walls"]==111
    assert sorted((i,j,m) for (i,j),m in contacts.items())==sorted(map(tuple,chosen["matched_or_common_contacts"]))
    skeleton=old["all_one_skeleton_continuations"]
    escape=None if skeleton["strict_escape_for_every_one_skeleton_centered_continuation"] else (
        residual_off_edges(geom,ts,chosen["residual"]))
    gaps=allocate(geom,ts,contacts,escape)
    chains=[certify(g,ts,geom["speed"]) for g in gaps]
    assert len(chains)+len(chosen["fully_covered_base_edges"])==164
    added=2*sum(x["interior_sites_per_sign"] for x in chains)
    vertices=2*sum(x["interior_sites_per_sign"]+1 for x in chains)
    files=[parent,polar,Path(__file__).resolve(),Path(__file__).with_name("extend_compact_nine_midpoint_polar_caps.py").resolve(),
           Path(__file__).with_name("check_conway_nine_entire_one_skeleton.py").resolve()]
    result=dict(status="FINITE_ANGLE_CHAINS_COVER_BOTH_SIGNS_ABOVE_ALL_164_BASE_EDGES",
                walls=111+added,added_walls=added,retained_old_walls=111,old_pole_vertices_retained=82,
                new_two_cap_finite_vertices=vertices,retained_covered_edges=chosen["fully_covered_base_edges"],
                chains=chains,all_one_skeleton_continuations=skeleton,
                alternative_residual_for_these_chains=escape[1] if escape else None,
                admitted_compact_nine_polytope=False,
                source_sha256={p.relative_to(ROOT).as_posix():digest(p) for p in files})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["status"],"total walls",111+added,"chains",len(chains),
          "new finite vertices",vertices,"universal escape",skeleton["strict_escape_for_every_one_skeleton_centered_continuation"],flush=True)


if __name__=="__main__":
    main()
