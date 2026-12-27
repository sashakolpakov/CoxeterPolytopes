"""Test finitely many exact positive D9 sphere laws on the complete registered H9 SDP."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys
from time import monotonic

from flint import fmpq,fmpq_mat
import numpy as np

from check_compact_diameter_interior_edge_probes import build_forms
from check_compact_divisor_radial_law import verify_two_frame_joint
from complete_compact_diameter_pair import completion
from register_compact_d9_radial_sphere import CHILD, data, forms
from solve_compact_distance_lp import ROOT,inherited_lock
from verify_compact_endpoint_primal_and_price import psd,rat


def q(value):
    return Q(int(value.numerator),int(value.denominator))


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(250000)
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as pair,compact_nine_traces as traces
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--atoms",type=Path,required=True);ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--seconds",type=int,default=420)
    args=ap.parse_args()
    src,out=(ROOT/args.atoms).resolve(),(ROOT/args.out).resolve()
    root=ROOT/CHILD
    if not __debug__ or out.exists() or out.parent!=root or not 20<=args.seconds<=680:
        raise ValueError("Fresh registered-child output and bounded time required")
    def read(p):return json.loads(p.read_bytes())
    ch=gate.file_digest(root/"model.json")
    registration_path=root/"registration/result.json"
    gate.check_registered_input(ch,registration_path)
    parent_hash=read(registration_path)["parent_input_sha256"]
    point=root/"primal1/original_point.exact.json";raw=read(point)
    digest=conic.digest_bytes(conic.canonical(raw));literal=read(root/"literal1/result.json")
    assert (ch,digest,literal["status"])==(literal["model_sha256"],literal["point_sha256"],"EXACT_FULL_ORIGINAL_H9_SDP_PRIMAL_REPLAY")
    old={k:Q(v) for k,v in raw.items()}
    report=read(src)
    assert report["point_sha256"]==digest and report["model_sha256"]==ch
    assert report["source_parent_model_sha256"]==parent_hash
    assert len(report["candidates"])<=12
    c=traces.trace_forms()[2]["D9"];a=pair.metric("D9");I=range(9)
    cell=pair.cell("diameter_D9_D9",a,c,a,c,True,("D9","D9"));pos=cell["coord"]
    h=[old[pos(0,i)] for i in cell["f"]]
    r=old[pos(0,1)];e=1-r*r
    assert list(map(Q,report["h"]))==h and Q(report["E"])==e and Q(report["r"])==r
    assert old[pos(0,0)]==1 and old["flow_D9_mass"]==1 and all(old[f"flow_D9_height_{i}"]==h[i] for i in I)
    original=[[old[pos(i,j)] for j in cell["f"]] for i in cell["f"]]
    C=fmpq_mat([[rat(v) for v in row] for row in c])
    affine,_=build_forms(("D9","D9"),(c,c))
    slacks={k:(Q(z.get(0,0))+r*z.get(1,0),[Q(z.get(i,0)) for i in range(2,11)])
            for k,z in affine.items() if all(i<11 for i in z) and any(i>=2 for i in z)}
    assert len(slacks)==22
    checked=[];candidates=[]
    for rec in report["candidates"]:
        ww=list(map(Q,rec["weights"]))
        pts=[list(map(Q,row)) for row in rec["points"]]
        assert len(ww)==len(pts)>0 and min(ww)>0 and sum(ww)==1
        assert all(len(row)==9 and min(row)>=0 for row in pts)
        scope=rec["scope"]
        assert scope in ("heights","affine","floor")
        if scope=="floor":assert all(min(row)>=Q(1,70) for row in pts)
        if scope in ("affine","floor"):
            assert all(a0+sum(v*x for v,x in zip(b,row))>=0 for a0,b in slacks.values() for row in pts)
        P=fmpq_mat([[rat(x) for x in row] for row in pts]);PC=P*C
        assert all(sum(PC[t,j]*P[t,j] for j in I)==rat(e) for t in range(len(ww)))
        wp=fmpq_mat([[rat(w)*P[t,j] for j in I] for t,w in enumerate(ww)])
        assert [sum(wp[t,j] for t in range(len(ww))) for j in I]==list(map(rat,h))
        second=P.transpose()*wp
        H=[[q(second[i,j]) for j in I] for i in I]
        assert H==[list(map(Q,row)) for row in rec["H"]]
        assert sum(c[i][j]*H[i][j] for i in I for j in I)==e
        checked.append(dict(label=rec["label"],scope=scope,atoms=len(ww),mean_recomputed=True,
                            second_moment_sha256=conic.digest_bytes(conic.canonical(H))))
        candidates.append((rec["label"],H))
    provenance=dict(model_sha256=ch,initial_point_sha256=digest,atom_input_sha256=gate.file_digest(src),
                    registered_parent_sha256=parent_hash,checked_atom_laws=checked,
                    candidate_count=len(checked),worker_sha256=gate.file_digest(Path(__file__)),accepted_bounds_changed=False)
    out.mkdir()
    if not candidates:
        conic.write_json(out/"result.json",dict(provenance,status="NO_SUPPORTED_CANDIDATES_IN_INPUT"));return
    tick=monotonic()
    full=conic.read_model(root/"model.json")
    assert (len(full["blocks"]),len(full["equations"]),len(full["variables"]))==(literal["cones"],literal["equations"],literal["variables"])
    assert set(full["variables"])==set(old) and gate.scientific_contract(full)["intrinsic_feature_coordinates"]==26
    _,params=data(gate)
    cuts=[b for b,_,_ in forms(conic,pair,traces,params)]
    assert full["blocks"][-6:]==cuts
    prep=root.parent/"retainedopen1sdp/ready"
    assert gate.verify_native(prep/"input.dat-s",prep/"solver_ready.json")["frozen_input_sha256"]==gate.file_digest(prep.parent/"model.json")
    sub={k:{j:Q(v) for j,v in row.items()} for k,row in read(prep/"equilibrated_substitutions.exact.json").items()}
    assert conic.digest_bytes(conic.canonical(sub))==read(prep/"result.json")["prepared_substitutions_sha256"]
    ij=[(i,j) for i in I for j in range(i,9)]
    cols=[f"flow_D9_square_{i}_{j}" for i,j in ij]
    assert all(sub[k]=={k:1} for k in cols)
    at={k:i for i,k in enumerate(cols)}
    updates={k:[(at[j],v) for j,v in row.items() if j in at] for k,row in sub.items() if not set(cols).isdisjoint(row)}
    epi={}
    for blk in full["blocks"]:
        n=blk["name"]
        if "_edge_capacity_" in n and n.endswith("_schur"):
            key=n[:-6];form=blk["entries"][0][0];assert form[key]==1
            epi[key]={v:-a for v,a in form.items() if v!=key}
    assert len(epi)==486
    varies=set(updates)|set(epi)|set(cell["coordinates"])
    labels=full["metadata"]["equality_labels"]
    changed_eq=[(n,k) for n,k in zip(labels,full["equations"],strict=True) if not varies.isdisjoint(k)]
    changed=sorted((bb for bb in full["blocks"] if any(not varies.isdisjoint(k) for rr in bb["entries"] for k in rr)),
                   key=lambda bb:len(bb["entries"]))
    # First price the original rows determined by H alone. Some exact atomic
    # covariances have thousands of denominator digits; those rows can give a
    # full rejection before computing any fourth-degree joint moment.
    directly_known={pos(axes[i],axes[j]) for axes in (cell["f"],cell["g"]) for i,j in ij}
    waiting=(set(cell["coordinates"])-directly_known)|set(epi)
    immediate_eq=[(n,ex) for n,ex in changed_eq if waiting.isdisjoint(ex)]
    immediate=[bb for bb in changed if len(bb["entries"])<=12 and
               all(waiting.isdisjoint(ex) for rr in bb["entries"] for ex in rr)]
    def val(eq,x):
        return sum((x[k] if a==1 else -x[k] if a==-1 else rat(a)*x[k] for k,a in eq.items()),fmpq(0))
    def bad(blk,x):
        row=blk["entries"]
        if len(row)==1:return val(row[0][0],x)<0
        try:psd([[val(v,x) for v in rr] for rr in row],np)
        except AssertionError:return True
        return False
    rejects=[]
    for index,(name,H) in enumerate(candidates):
        if monotonic()-tick>args.seconds:break
        x=dict(old);delta=[H[i][j]-original[i][j] for i,j in ij]
        for k,row in updates.items():x[k]+=sum(a*delta[j] for j,a in row)
        for axes in (cell["f"],cell["g"]):
            for i,j in ij:x[pos(axes[i],axes[j])]=H[i][j]
        before={k:rat(v) for k,v in x.items()};before[""]=fmpq(1)
        reason=next((n for n,row in immediate_eq if val(row,before)),None)
        if reason is None:reason=next((bb["name"] for bb in immediate if bad(bb,before)),None)
        if reason is not None:
            rejects.append(dict(index=index,label=name,violated_registered_row=reason))
            print("Supported law",index,name,"rejected at",reason,flush=True)
            continue
        joint,_=completion(h,H,a,e,"product_with_residual",cell)
        for j in range(cell["size"]):
            if j!=1:joint[pos(1,j)]=r*joint[pos(0,j)]
        x.update(joint)
        assert all(x[f"flow_D9_square_{i}_{j}"]==H[i][j] for i,j in ij)
        xx={k:rat(v) for k,v in x.items()};xx[""]=fmpq(1)
        for k,row in epi.items():
            xx[k]=max(fmpq(0),val(row,xx));x[k]=q(xx[k])
        assert all(k in varies or v==old[k] for k,v in x.items())
        assert all(not bad(bb,xx) for bb in cuts)
        reason=next((n for n,eq in changed_eq if val(eq,xx)),None)
        if reason is None:reason=next((bb["name"] for bb in changed if bad(bb,xx)),None)
        if reason is not None:
            rejects.append(dict(index=index,label=name,violated_registered_row=reason))
            print("Supported law",index,name,"rejected at",reason,flush=True)
            continue
        assert all(not val(eq,xx) for eq in full["equations"]) and all(not bad(bb,xx) for bb in full["blocks"])
        joint_entries=verify_two_frame_joint(x,pos,h,H,a,e,r)
        conic.write_json(out/"original_point.exact.json",x)
        digest2=conic.digest_bytes(conic.canonical(read(out/"original_point.exact.json")))
        conic.write_json(out/"result.json",dict(provenance,status="EXACT_FULL_REGISTERED_PRIMAL_WITH_FINITE_HEIGHT_SPHERE_LAW",
                point_sha256=digest2,chosen_index=index,chosen_label=name,joint_entries_verified=joint_entries,
                atom_witness=src.relative_to(ROOT).as_posix(),rejected=rejects,cones=len(full["blocks"]),
                equations=len(full["equations"]),variables=len(x)))
        print("Full exact sphere-supported primal",index,name,joint_entries,flush=True)
        return
    conic.write_json(out/"result.json",dict(provenance,status="NO_FULL_PRIMAL_IN_TESTED_SUPPORTED_LAWS",
                rejected=rejects,tested=len(rejects),untested=len(candidates)-len(rejects),
                rejection_counts=dict(Counter(row["violated_registered_row"] for row in rejects))))


if __name__=="__main__":
    main()
