"""Replay a literal original-coordinate H9 point and price every joint interior-edge test."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
import json
import os
from pathlib import Path
import sys
from time import monotonic

from flint import fmpq,fmpq_mat
from solve_compact_distance_lp import ROOT,inherited_lock
from check_compact_diameter_interior_edge_probes import price


@lru_cache(maxsize=32000)
def rat(x):return fmpq(x.numerator,x.denominator)


def dominance(rows,np):
    """An integer congruence turning a rational matrix strictly diagonally dominant."""
    if not rows:return True
    if all(row[i]>sum(abs(x) for j,x in enumerate(row) if j!=i) for i,row in enumerate(rows)):return True
    try:whiten=np.linalg.inv(np.linalg.cholesky(np.asarray([[float(x) for x in row] for row in rows])))
    except np.linalg.LinAlgError:return False
    if not np.all(np.isfinite(whiten)):return False
    # Positive row scalings preserve a proposed congruence. All evidence
    # after proposal generation is integral/rational exact.
    whiten/=np.max(abs(whiten),axis=1)[:,None]
    T=fmpq_mat([[round(float(x)*2**43) for x in row] for row in whiten])
    H=T*fmpq_mat(rows)*T.transpose()
    return all(H[i,i]>sum(abs(H[i,j]) for j in range(len(rows)) if i!=j) for i in range(len(rows)))


def psd(rows,np):
    n=len(rows)
    assert all(row[j]==rows[j][i] for i,row in enumerate(rows) for j in range(i))
    assert all(row[i]>=0 for i,row in enumerate(rows))
    assert all(row[i] or not any(row) for i,row in enumerate(rows))
    selected=[i for i,row in enumerate(rows) if row[i]]
    if not selected:return "zero"
    if len(selected)>24:
        # Remove literal proportional row/column pairs before testing the
        # principal compression. Each discarded row has a verified scalar
        # multiple representative across every original column.
        seen={};keep=[]
        for i in selected:
            row=rows[i];leading=next(x for x in row if x);key=tuple(x/leading for x in row)
            if key not in seen:seen[key]=i;keep.append(i)
        selected=keep
    K=[[rows[i][j] for j in selected] for i in selected]
    if len(K)>24:
        if dominance(K,np):return "exact_integer_congruence"
        # Resolve small singular leading blocks, including any deterministic
        # diameter coordinate. This uses only the literal rational matrix.
        first=min(22,len(K));z=fmpq(0)
        for i in range(first):
            p=K[i][i]
            assert p>=0
            if not p:
                assert not any(K[i][i:]);continue
            for j in range(i+1,len(K)):
                v=K[j][i]/p
                if v:
                    for l in range(j,len(K)):
                        K[j][l]-=v*K[i][l];K[l][j]=K[j][l]
        K=[row[first:] for row in K[first:]]
        assert all(row[i]>=0 and (row[i] or not any(row)) for i,row in enumerate(K))
        keep=[i for i,row in enumerate(K) if row[i]!=z]
        K=[[K[i][j] for j in keep] for i in keep]
        if dominance(K,np):return "exact_schur_and_integer_congruence"
    # The roots of det(tI+K) are real. Nonnegative coefficients forbid a
    # positive root, exactly characterizing PSD for a symmetric K.
    assert not K or all(x>=0 for x in (-fmpq_mat(K)).charpoly().coeffs())
    return "exact_characteristic_polynomial"


def main():
    start=monotonic();os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock();sys.set_int_max_str_digits(200000)
    ap=ArgumentParser(description=__doc__)
    for name in ("model","point","out"):ap.add_argument("--"+name,type=Path,required=True)
    a=ap.parse_args();model,point,out=[(ROOT/p).resolve() for p in (a.model,a.point,a.out)]
    if not __debug__ or out.parent!=model or out.exists() or not model.is_relative_to(ROOT/"results") or not point.is_relative_to(model):
        raise ValueError("Use original data and a fresh replay output in the same registered model")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,compact_diameter_pair as pair,compact_nine_traces as traces,solver_gate as gate
    import numpy as np
    def read(f):return json.loads(f.read_bytes())
    model_hash=gate.file_digest(model/"model.json");gate.check_registered_input(model_hash,model/"registration/result.json")
    raw=read(point);ph=conic.digest_bytes(conic.canonical(raw));report=read(point.parent/"result.json")
    assert report["model_sha256"]==model_hash and report["point_sha256"]==ph and all(type(v) in (int,str) for v in raw.values())
    x={k:rat(Q(v)) for k,v in raw.items()};x[""]=fmpq(1)
    out.mkdir()
    def progress(stage,**kw):
        with (out/"progress.jsonl").open("a") as f:f.write(json.dumps(dict(stage=stage,seconds=round(monotonic()-start,3),**kw))+"\n")
        print(stage,kw,flush=True)
    full=conic.read_model(model/"model.json")
    assert set(full["variables"])==set(raw)
    C=traces.trace_forms()[2];forms={}
    for t,u in combinations_with_replacement(pair.TYPES,2):
        tag=(t+"_"+u).replace(":","_");cell=pair.cell("diameter_"+tag,pair.metric(t),C[t],pair.metric(u),C[u],t==u,(t,u))
        m=fmpq_mat([[x[cell["coord"](i,j)] for j in range(101)] for i in range(101)])
        forms[tag]=price(m,(t,u),(C[t],C[u]))
    conic.write_json(out/"joint_pricing.json",dict(model_sha256=model_hash,point_sha256=ph,cells=forms))
    progress("joint_pricing_written")
    def value(e):
        return sum((x[k] if a==1 else -x[k] if a==-1 else rat(a)*x[k] for k,a in e.items()),fmpq(0))
    for i,e in enumerate(full["equations"]):assert value(e)==0,i
    counts=Counter()
    for b in full["blocks"]:
        m=b["entries"]
        if len(m)==1:
            assert value(m[0][0])>=0,b["name"]
            counts["scalar"]+=1
        else:
            if len(m)>=80:progress("checking_large_matrix",name=b["name"],order=len(m))
            try:kind=psd([[value(e) for e in row] for row in m],np)
            except AssertionError as exc:raise AssertionError("Original PSD cone failed: "+b["name"]) from exc
            counts[kind]+=1
    r=Q(raw["diameter_D9_D9_0_1"]);energy=Q(raw["E_D9"])
    assert Q(raw["flow_D9_mass"])==1 and energy==1-r*r
    conic.write_json(out/"result.json",dict(status="EXACT_FULL_ORIGINAL_H9_SDP_PRIMAL_REPLAY",
        point_sha256=ph,model_sha256=model_hash,point_file_sha256=gate.file_digest(point),
        equations=len(full["equations"]),cones=len(full["blocks"]),variables=len(full["variables"]),
        methods=dict(counts),reciprocal_cosh=r,diameter="arcosh("+str(1/r)+")",energy=energy,
        pricing=gate.file_digest(out/"joint_pricing.json"),elapsed_seconds=monotonic()-start,
        checker_sha256=gate.file_digest(Path(__file__)),accepted_bounds_changed=False))
    progress("full_original_pass",cones=sum(counts.values()))


if __name__=="__main__":main()
