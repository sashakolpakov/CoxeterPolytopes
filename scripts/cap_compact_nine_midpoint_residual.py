"""Cap the named six-vertex survivor of the 28,353-wall Coxeter construction."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

from flint import arb,ctx
from check_compact_wall_example import example
from check_conway_nine_entire_one_skeleton import minimum
from extend_compact_nine_midpoint_polar_caps import (
    amplitude,digest,field_interval,geometry,initial_common,matched_scales,sqrt_upper)
from solve_compact_distance_lp import ROOT,inherited_lock


def point(geom,weights):
    cs=geom["cs"]
    norm=sum(u*v*cs[i][j] for i,u in weights for j,v in weights).sqrt()
    cc=[sum(u*cs[i][k] for i,u in weights)/norm for k in range(len(cs))]
    active=set.intersection(*(geom["active"][i] for i,u in weights))
    return dict(norm=norm,cc=cc,active=active,weights=weights)


def old_end(geom,p):
    w=p["weights"];N=p["norm"]
    c=sum(u*geom["cox"][i] for i,u in w)/N
    delta=geom["delta"]
    b=sum(u*geom["beta_side"][i] for i,u in w)/N
    u=(delta*c-b)/amplitude(delta)
    rr=sqrt_upper(c*c-1-u*u)
    result=[]
    for h,(t,v,k,U) in enumerate(zip(geom["time"],geom["space"],geom["k"],geom["trans"])):
        d=max((t*c-v*sqrt_upper(c*c-1)).lower(),
              (t*c-u*U-rr*sqrt_upper(v*v-U*U)).lower(),
              (sum(wt*geom["end"][i][h] for i,wt in w)/N).lower())
        for z in p["active"]-{geom["side"]}:
            d=max(d,(k*k-1+geom["kappa"][z][h]**2).sqrt().lower())
        assert d>k
        result.append((d,k))
    return c,result


def old_geometry(geom,ts,certs):
    out=[]
    for rec in certs:
        i,j=rec["edge"];n=rec["interior_sites_per_sign"]
        C=geom["cs"][i][j];L=C.acosh()
        def values(s):
            li,lj=[(amplitude(s)*amplitude(ts[h])/(s*ts[h])).acosh() for h in (i,j)]
            st=(1+1/(s*s)).acosh()
            return li,st,li+lj+(n-1)*st-L
        lo,hi=arb(rec["lower_scale"]),arb(rec["upper_scale"])
        assert values(lo)[2]>0 and values(hi)[2]<0
        for _ in range(110):
            m=(lo+hi)/2
            f=values(m)[2]
            if f>0:lo=m
            elif f<0:hi=m
            else:break
        s=lo.union(hi);li,st,_=values(s)
        out.append((i,j,n,s,li,st,C,(C*C-1).sqrt()))
    return out


def global_belt_heights(p):
    _,_,dot,roots,_,_,raw,norms,_=example()
    beta=[]
    for z,b in enumerate(roots):
        vv=sum(u*(-field_interval(dot(raw[i],b))/(2*field_interval(norms[i])).sqrt())
               for i,u in p["weights"])/p["norm"]
        if z in p["active"]:
            assert vv.contains(0)
        else:
            assert vv>0
        beta.append(vv)
    return beta


def make_constraint(tag,L,A):
    # The known-wall cosine equals L*t-A*sqrt(1+t^2). It is increasing
    # since L>A. A==0 denotes a belt side, with exact product -L*t.
    assert L>A and A>=0
    delta=L*L-A*A
    def scale(c):
        return (c*L+A*(delta+c*c).sqrt())/delta if A!=0 else c/L
    return tag,L,A,scale(arb(1)),scale


def threshold_pool(geom,ts,p,beta,chains):
    rows=[make_constraint(("belt",j),v,arb(0)) for j,v in enumerate(beta) if j not in p["active"]]
    rows.extend(make_constraint(("vertex",k),s*p["cc"][k],amplitude(s)) for k,s in enumerate(ts))
    for i,j,n,s,li,st,C,sh in chains:
        B=(p["cc"][j]-C*p["cc"][i])/sh
        for h in range(n):
            pos=li+h*st
            cc=p["cc"][i]*pos.cosh()+B*pos.sinh()
            rows.append(make_constraint(("chain",i,j,h),s*cc,amplitude(s)))
    return rows


def exclusion(v,angles):
    if v<0:return "positive Gram product"
    for m in range(2,len(angles)-1):
        if v>angles[m] and v<angles[m+1]:
            return [m,m+1]
    return None


def fit(rows,c0,end,speed):
    angles=[None,None,arb(0)]+[(arb.pi()/m).cos() for m in range(3,1026)]
    rows=sorted(rows,key=lambda x:-float(x[3]))
    tag,L,A,dotted,scale=rows[0]
    distinct=all(dotted>z[3] for z in rows[1:])
    rules=[(m,scale(angles[m])) for m in range(2 if A!=0 else 3,129)]
    # If every finite angle tried fails, produce an exactly specified dyadic
    # all-dotted scale. The non-root fallback makes no optimality claim.
    upper=1
    while not (arb(upper)>dotted and min(arb(upper)*d-amplitude(arb(upper))*k for d,k in end)>1
               and arb(upper)*c0>amplitude(arb(upper))*speed):
        upper*=2
    rules.append((None,arb(upper)))
    failures=[]
    for m,t in rules:
        a=amplitude(t)
        if not (t*c0>a*speed and all(t*d-a*k>1 for d,k in end)):
            failures.append(dict(order=m,certified_disallowed=False,reason="uniform end or marked-point bound"))
            continue
        blocked=None
        for h,(name,l,b,threshold,_) in enumerate(rows):
            if (m is not None and h==0) or t>threshold:
                continue
            value=t*l-a*b
            if value>1:continue
            gap=exclusion(value,angles)
            blocked=dict(order=m,wall=name,cosine_interval=str(value),excluded_between_orders=gap,
                         certified_disallowed=bool(gap))
            break
        if blocked:
            failures.append(blocked);continue
        worst=min((t*l-a*b-1).lower() for h,(_,l,b,_,_) in enumerate(rows) if m is None or h!=0)
        assert worst>0
        endgap=min((t*d-a*k-1).lower() for d,k in end)
        return t,dict(additional_contact_wall=tag if m else None,additional_contact_order=m,
                      first_limiting_known_wall=tag,limiting_wall_unique=distinct,
                      exact_scale_formula=("inverse cosine equation for the specified old wall and order" if m else str(upper)),
                      maximum_radius_at_this_center_proved=bool(m and distinct and all(z["certified_disallowed"] for z in failures)),
                      failed_smaller_scales=failures,scale=str(t),radius=str((1/t).asinh()),
                      minimum_dotted_known_wall_margin=str(worst),minimum_dotted_end_margin=str(endgap),
                      strict_marked_pq_slack=str(t*c0-a*speed))
    raise ValueError("No verified scale")


def next_ray(geom,ts,p,t,chains):
    n=len(ts)
    for ids in combinations(range(n),3):
        q=point(geom,[(i,1) for i in ids])
        active=q["active"]-{geom["side"]}
        if not active or len(q["active"])>=7:continue
        vgap=min((s*c-amplitude(s)).lower() for s,c in zip(ts,q["cc"]))
        nc=sum(w*q["cc"][i] for i,w in p["weights"])/p["norm"]
        newgap=(t*nc-amplitude(t)).lower()
        if min(vgap,newgap)<=0:continue
        margins=[]
        for i,j,N,s,li,st,C,sh in chains:
            lower=minimum(q["cc"][i],(q["cc"][j]-C*q["cc"][i])/sh,li,li+(N-1)*st)
            margin=(s*lower-amplitude(s)).lower()
            if margin<=0:break
            margins.append(margin)
        if len(margins)!=len(chains):continue
        z=min(active)
        end=min(((k*k-1+a*a).sqrt()-k).lower() for k,a in zip(geom["k"],geom["kappa"][z]))
        assert end>0
        return dict(weights_on_unit_vertices=q["weights"],both_null_rays_survive=True,
                    minimum_strict_old_vertex_cap_slack=str(vgap),minimum_strict_chain_cap_slack=str(min(margins)),
                    minimum_strict_new_cap_slack=str(newgap),end_support=z,minimum_strict_end_slack=str(end),
                    common_minimum_slack_apart_from_supporting_belt=str(min(end,vgap,newgap,min(margins))))
    raise ValueError("No residual certified among tested face points")


def main():
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args();out=(ROOT/args.out).resolve()
    assert __debug__ and out.is_relative_to(ROOT/"results") and not out.exists()
    ctx.prec=384
    names=("midpoint_bridge","midpoint_polar_caps","midpoint_full_skeleton")
    paths=[ROOT/f"results/compact_nine_{name}_20261226.json" for name in names]
    br,po,sk=[json.loads(q.read_bytes()) for q in paths]
    for data in (po,sk):
        for name,val in data["source_sha256"].items():assert digest(ROOT/name)==val
    assert sk["walls"]==28353 and po["winner"]=="matched"
    cone=sk["all_one_skeleton_continuations"]
    assert cone["strict_escape_for_every_one_skeleton_centered_continuation"]
    geom=geometry(br)
    common,_,_=initial_common(geom)
    ts,matched,_=matched_scales(geom,common)
    assert sorted((i,j,m) for (i,j),m in matched.items())==sorted(map(tuple,po["matched"]["matched_or_common_contacts"]))
    p=point(geom,cone["weights_on_unit_vertices"])
    assert p["active"]=={5,6,7}
    c0,end=old_end(geom,p)
    chains=old_geometry(geom,ts,sk["chains"])
    beta=global_belt_heights(p)
    rows=threshold_pool(geom,ts,p,beta,chains)
    assert len(rows)==8+41+sk["added_walls"]//2
    t,spec=fit(rows,c0,end,geom["speed"])
    y=next_ray(geom,ts,p,t,chains)
    sources=[*paths,Path(__file__).resolve(),Path(__file__).with_name("extend_compact_nine_midpoint_polar_caps.py").resolve(),
             Path(__file__).with_name("check_conway_nine_entire_one_skeleton.py").resolve()]
    result=dict(status="CAPPED_BOTH_SIX_VERTEX_RESIDUAL_RAYS_AND_CERTIFIED_NEXT_ESCAPE",
                walls=sk["walls"]+2,source_center=cone["weights_on_unit_vertices"],source_center_face_dimension=5,
                right_belt_contacts_per_new_wall=[5,6,7],total_finite_contacts_per_new_wall=3+int(spec["additional_contact_order"] is not None),
                strict_excluded_ideal_violation=str(amplitude(t)-t),prescription=spec,
                next_escape=y,admitted_compact_nine_polytope=False,
                source_sha256={z.relative_to(ROOT).as_posix():digest(z) for z in sources})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["status"],"total",result["walls"],"new contact",spec["additional_contact_wall"],spec["additional_contact_order"],
          "optimal",spec["maximum_radius_at_this_center_proved"],"next",y["weights_on_unit_vertices"],
          "minimum slack",y["common_minimum_slack_apart_from_supporting_belt"],flush=True)


if __name__=="__main__":
    main()
