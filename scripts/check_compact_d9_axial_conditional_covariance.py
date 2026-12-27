"""Exact distribution-independent mixed-moment price on the shared-wall event and its complement."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from pathlib import Path
import json
import sys

from check_compact_d9_axial_atom_support import ROOT,PARENT,N,conic,ctx,gate,inherited_lock,unit,trace_forms,factors,conditional_factors,support_extrema,rat,q,fmpq_mat

SRC=ROOT/"results/compact_d9_axial_atom_support_20261226.json"


def run(raw):
    import numpy as np
    C=trace_forms()[2]["D9"]
    base=factors(C); extra=conditional_factors(C)[4]
    p=Q(raw["shared_wall_D9_6_label4_mass"]); assert Q(raw["shared_wall_D9_6_label5_mass"])==0
    assert p==Q(raw["flow_D9_wall_6_0_mass"]) and 0<p<1
    h=[Q(raw[f"flow_D9_height_{i}"]) for i in range(N)]
    hm=[Q(raw[f"flow_D9_wall_6_0_height_{i}"]) for i in range(N)]
    m0,m1=1-p,p
    mu0,mu1=[v-w for v,w in zip(h,hm)],hm
    H=fmpq_mat([[rat(raw[f"flow_D9_square_{min(i,j)}_{max(i,j)}"]) for j in range(N)] for i in range(N)])
    cov=np.asarray([[float(H[i,j])-float(h[i])*float(h[j]) for j in range(N)] for i in range(N)])
    c=np.array(mu1,dtype=float)/float(m1)-np.array(mu0,dtype=float)/float(m0)
    within=cov-float(m0*m1)*np.outer(c,c)
    def rounding(v):
        return [Q(round(x/max(abs(v))*10**6),10**6) for x in v]
    dirs={**{f"height{i}":unit(i) for i in range(N)},**{f"axial{i}":C[i] for i in range(N)},
          **{f"weyl{i}":[s-2*int(j<i) for j,s in enumerate(C[0])] for i in range(N)}}
    # The Euclidean Weyl coordinates give an exact tight frame for the energy trace.
    assert all(sum(dirs[f"weyl{k}"][i]*dirs[f"weyl{k}"][j] for k in range(N))==2*C[i][j]
               for i,j in product(range(N),repeat=2))
    _,ev=np.linalg.eigh(within)
    dirs.update({f"within{i}":rounding(ev[:,i]) for i in range(N)})
    dirs["discriminant"]=rounding(np.linalg.solve(cov,c))
    dirs["separation"]=rounding(c)
    for k,row in extra.items():
        dirs["wall_"+k]=row[1]
    ds=list(dirs)
    def intervals(forms):
        _,proof=support_extrema(C,forms,dirs)
        scope={}
        for k in ds:
            lo=-proof[f"dual_upper_{k}_-1"]["upper"]
            hi=proof[f"dual_upper_{k}_1"]["upper"]
            assert lo<=hi
            scope[k]=(lo,hi)
        return scope,proof
    global_range,ga=intervals(base)
    local_range,la=intervals(dict(base,**extra))
    for k in ds: # Both certificates apply on the label.
        local_range[k]=(max(local_range[k][0],global_range[k][0]),min(local_range[k][1],global_range[k][1]))
    feats=fmpq_mat([[rat(x) for x in dirs[k]] for k in ds])
    centered=feats*H*feats.transpose()
    h0=feats*fmpq_mat([[rat(x)] for x in mu0]);h1=feats*fmpq_mat([[rat(x)] for x in mu1])
    first_violations=[]
    for name,z,ranges,mass in (("ordinary",h0,global_range,m0),("shared",h1,local_range,m1)):
        for i,key in enumerate(ds):
            a,b=ranges[key];value=q(z[i,0])
            if not a*mass<=value<=b*mass:
                first_violations.append((name,key,value,a*mass,b*mass))
    def bounds(i,j,ranges,mass,vals):
        a,b=ranges[ds[i]]; c,d=ranges[ds[j]]
        v,w=q(vals[i,0]),q(vals[j,0])
        lower=max(a*w+c*v-a*c*mass,b*w+d*v-b*d*mass)
        upper=min(a*w+d*v-a*d*mass,b*w+c*v-b*c*mass)
        if i==j:
            lower=max(lower,v*v/mass)
        return lower,upper
    negative=[];covbound={}
    for i,j in combinations_with_replacement(range(len(ds)),2):
        key=(ds[i],ds[j])
        x=q(centered[i,j])
        l0,u0=bounds(i,j,global_range,m0,h0)
        l1,u1=bounds(i,j,local_range,m1,h1)
        for tag,slack in (("low",x-l0-l1),("upper",u0+u1-x)):
            if slack<0: negative.append((slack,tag,*key))
        covbound[(i,j)]=(max(l1,x-u0),min(u1,x-l0))
    r=Q(raw["diameter_D9_D9_0_1"]); assert Q(raw["diameter_D9_D9_1_1"])==r*r
    target=m1*(1-r*r)
    def energy(ids, coeff):
        lo=hi=Q(0)
        for i,j in combinations_with_replacement(range(len(ids)),2):
            k,l=sorted((ids[i],ids[j]))
            a,b=covbound[(k,l)]
            factor=coeff(i,j)
            a,b=(a,b) if factor>=0 else (b,a)
            lo+=factor*a
            hi+=factor*b
        return dict(lower=lo,upper=hi,forced_energy=target,passes=lo<=target<=hi)
    tests={
        "Weyl":energy([ds.index(f"weyl{k}") for k in range(N)],lambda i,j:Q(i==j,2)),
        "height":energy([ds.index(f"height{k}") for k in range(N)],lambda i,j:C[i][j]*(1 if i==j else 2)),
    }
    return dict(active_label=4,occupation=m1,number_of_directions=len(ds),number_of_pairs=len(covbound),
                failed_conditional_means=first_violations,negative_paired_bounds=len(negative),
                worst_five=sorted(negative)[:5],energy_tests=tests,
                global_certificates=ga,shared_label_certificates=la)


def main():
    inherited_lock()
    ctx.prec=256;sys.set_int_max_str_digits(300000)
    args=ArgumentParser(description=__doc__);args.add_argument("--out",type=Path,required=True);a=args.parse_args()
    out=(ROOT/a.out).resolve();assert not out.exists() and out.is_relative_to(ROOT/"results") and __debug__
    rc=json.loads((PARENT/"result.json").read_bytes());raw=json.loads((PARENT/"original_point.exact.json").read_bytes())
    parent=json.loads(SRC.read_bytes())
    assert parent["status"]=="EXACT_D9_AXIAL_ATOM_AND_DEGREE_TWO_SUPPORT_PRICING"
    assert parent["parent_point_sha256"]==rc["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    for f,s in parent["source_sha256"].items():assert gate.file_digest(ROOT/f)==s
    result=run(raw)
    files=[Path(__file__),ROOT/"scripts/check_compact_d9_axial_atom_support.py",SRC,ROOT/"research/global_formulation/compact_d9_conditional_axial_squares.md"]
    conic.write_json(out,dict(status="EXACT_D9_CONDITIONAL_AXIAL_SQUARE_PRICING",pricing=result,
        parent_point_sha256=rc["point_sha256"],source_sha256={str(f.resolve().relative_to(ROOT)):gate.file_digest(f) for f in files},
        accepted_bounds_changed=False))
    print("Conditional squares",result["number_of_pairs"],"violations",result["negative_paired_bounds"],
          "energy",{k:v["passes"] for k,v in result["energy_tests"].items()},flush=True)


if __name__=="__main__":
    main()
