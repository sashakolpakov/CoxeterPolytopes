"""Repair a preflight-bound H9 SDPA xVec or original-mode SCS vector.

Use --model MODEL --ready ready1 --run native1 --output nativeFace1 under the
scientific watchdog. This candidate search uses the existing rational face and
projection routines. It keeps the native frame masses and radius free, reads
only the prepared variable order and affine map, and needs no second numerical
solve. For original-mode SCS, pass its run directory and --digits 0 to preserve
every binary64 coordinate exactly. Acceptance rechecks every original equality
and cone after file reload.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from math import isfinite
import mmap
import os
from pathlib import Path
import sys

import repair_compact_nine_iterative as faces
import verify_compact_endpoint_primal_and_price as exact
from solve_compact_distance_lp import ROOT, inherited_lock

sys.path.insert(0,str(ROOT))
from research.global_formulation import conic, feasibility, solver_gate as gate


def variable_order(path):
    # The ordinary retained JSON export puts this sorted top-level field last.
    # Read just that suffix; permit other export layouts via normal JSON parsing.
    token=b'\n  "variables": '
    with path.open("rb") as stream, mmap.mmap(stream.fileno(),0,access=mmap.ACCESS_READ) as data:
        at=data.rfind(token)
        if at>=0:
            suffix=data[at+len(token):].decode("utf-8")
            names,end=json.JSONDecoder().raw_decode(suffix)
            if isinstance(names,list) and suffix[end:].strip()=="}":
                return names
    return json.loads(path.read_bytes())["variables"]


def checked_seed(folder,ready,run):
    def read(path):
        return json.loads(path.read_bytes())
    checked=gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
    registration=folder/"registration/result.json"
    model=folder/"model.json"
    model_hash=gate.file_digest(model)
    gate.check_registered_input(model_hash,registration)
    assert checked["frozen_input_sha256"]==model_hash
    report=read(run/"result.json")
    assert checked==report["verified_preflight"]
    matrix=ready/"equilibrated.exact.json"
    maps=ready/"equilibrated_substitutions.exact.json"
    gate_record=read(ready/"solver_ready.json")
    for path in (matrix,maps,model):
        assert gate_record["bound_artifacts"][str(path.relative_to(ROOT))]==gate.file_digest(path)
    # Keep only the prepared variable order. Its matrix is already byte-bound
    # by verify_native. All equalities and cones are read from the original.
    names=variable_order(matrix)
    assert len(set(names))==len(names)
    paths=[Path(__file__),Path(faces.__file__),Path(exact.__file__),Path(conic.__file__),Path(feasibility.__file__),
           Path(gate.__file__),model,registration,matrix,maps,ready/"result.json",ready/"solver_ready.json",
           run/"result.json"]
    jobs=[report]
    if (run/"solution.npz").exists():
        import numpy as np
        from compare_conic_solvers_20261126 import checked_encoding
        from research.global_formulation import conic_backend
        assert report["mode"]=="original" and report["native"]["backend"]=="SCS"
        assert report["status"]=="ALTERNATIVE_SOLVER_RETURNED_REQUIRES_ORIGINAL_CHECK"
        encoding=(ROOT/report["source_encoding"]).resolve()
        assert encoding.parent==folder
        encoded_job=read(encoding/"result.json")
        assert encoded_job["verified_preflight"]==checked
        assert set(encoded_job["encoding_file_sha256"])=={"A.npz","vectors.npz","layout.json"}
        jobs.append(encoded_job)
        solution=run/"solution.npz"
        assert report["solution_sha256"]==gate.file_digest(solution)
        cached,full_layout=checked_encoding(encoding,checked)
        data,layout=conic_backend.original_feasibility(cached,full_layout)
        spec=read(run/"problem.json")
        rows,cols=data["A"].shape
        assert spec["layout"]==layout and spec["shape"]==[rows,cols] and spec["mode"]=="original"
        assert spec["nonzeros"]==data["A"].nnz and cols==len(names)
        del data,cached,layout,full_layout,spec
        with np.load(solution,allow_pickle=False) as archive:
            assert set(archive.files)=={"x","y","s"}
            assert archive["s"].shape==archive["y"].shape==(rows,)
            vector=archive["x"]
            assert vector.shape==(cols,) and vector.dtype==np.float64 and np.isfinite(vector).all()
            raw=[Q.from_float(float(v)) for v in vector]
        source=dict(backend="SCS",mode="original",phase=report["native"]["native_status"],
                    saved_input_format="IEEE-754 binary64",solution_sha256=report["solution_sha256"])
        paths.extend(encoding/k for k in (*encoded_job["encoding_file_sha256"],"result.json"))
        paths.extend([run/"problem.json",solution,Path(conic_backend.__file__),ROOT/"scripts/compare_conic_solvers_20261126.py"])
    else:
        native=run/"native.result"
        metadata=read(run/"native_metadata.json")
        assert checked==metadata["preflight_check"] and metadata["input_sha256"]==checked["native_input_sha256"]
        checkpoint=report["checkpoint"]
        assert checkpoint["complete_free_vector_and_both_cone_arrays"] is True
        assert checkpoint["file_sha256"]==gate.file_digest(native)
        raw,phase=conic.native_vector(native)
        assert len(raw)==len(names)+1==checkpoint["free_variables"]
        assert phase==checkpoint["native_phase"] and raw[-1]==Q(checkpoint["native_common_margin"])
        source=dict(backend="SDPA",mode="auxiliary",phase=phase,native_margin=raw.pop(),
                    saved_input_format="native decimal xVec",solution_sha256=checkpoint["file_sha256"])
        paths.extend([run/"native_metadata.json",native])
    for job in jobs:
        for name,pin in job["source_bindings"].items():
            assert gate.file_digest(ROOT/name)==pin["sha256"]
    subs={k:{v:Q(c) for v,c in row.items()} for k,row in read(maps).items()}
    return names,raw,subs,paths,model_hash,source


def approximate(value):
    try:
        value=float(value)
    except (OverflowError,ValueError):
        return None
    return value if isfinite(value) else None


def negative_direction(rows,np):
    """Return a rational vector only after checking its original quadratic value."""
    from flint import fmpq
    n=len(rows)
    def check(v):
        value=sum((a*b*rows[i][j] for i,a in v.items() for j,b in v.items()),fmpq(0))
        if value>=0:
            return None
        norm=sum(a*a for a in v.values())
        return dict(direction={i:str(a) for i,a in v.items()},quadratic_value=str(value),
                    squared_norm=str(norm),rayleigh_quotient=str(value/norm),rayleigh_approx=approximate(value/norm))
    for i in range(n):
        if rows[i][i]<0:
            return check({i:fmpq(1)})
        for j in range(i):
            d,c=rows[j][j],rows[i][j]
            if d and c*c>d*rows[i][i]:
                return check({i:fmpq(1),j:-c/d})
            if d==0 and c:
                return check({i:fmpq(1),j:-(abs(rows[i][i])+1)/(2*c)})
    # Use the floating spectrum only to suggest a direction. All reported signs
    # are exact in the original cone. Dividing by the largest entry avoids
    # overflowing the numerical eigensolver on a rescaled rational block.
    largest=max(abs(x) for row in rows for x in row)
    if largest:
        try:
            _,vec=np.linalg.eigh(np.array([[float(x/largest) for x in row] for row in rows]))
            v=vec[:,0]
            v=v/np.max(np.abs(v))
            for bits in (8,20,35,50):
                integers=[round(float(x)*2**bits) for x in v]
                result=check({i:fmpq(a) for i,a in enumerate(integers) if a})
                if result:
                    return result
        except (np.linalg.LinAlgError,ValueError,OverflowError):
            pass
    return dict(direction=None,reason="Original exact PSD test rejected the block; bounded direction search exhausted")


def endpoint_diagnostics(point,jung_row):
    deficit=1-sum(v for k,v in point.items() if k.startswith("E_"))
    radius=point["strict_cosh_squared_radius"]
    cells={}
    for types in ("D9_D9","D9_E8_1","E8_1_E8_1"):
        tag="diameter_"+types
        if tag+"_1_1" in point:
            cells[types]=dict(mass=str(point[tag+"_0_0"]),reciprocal_diameter_second_moment=str(point[tag+"_1_1"]))
    info=dict(diameter_deficit=str(deficit),diameter_deficit_approx=approximate(deficit),
              strict_cosh_squared_radius=str(radius),strict_radius_determinant=str(radius*deficit-1),
              strict_radius_determinant_approx=approximate(radius*deficit-1),
              endpoint_cells=cells)
    if jung_row is not None:
        slack=conic.value(jung_row,point)
        info.update(all_center_nine_contact_gap_slack=str(slack),all_center_nine_contact_gap_slack_approx=approximate(slack))
    return info


def inspect(original,blocks,point,limit,census=False):
    import numpy as np
    from flint import fmpq
    values={k:exact.rat(v) for k,v in point.items()}
    values[""]=fmpq(1)
    def evaluate(row):
        return sum((values[k] if c==1 else -values[k] if c==-1 else exact.rat(c)*values[k] for k,c in row.items()),fmpq(0))
    failed=[]
    witnesses=[]
    scalar_count=0
    scalar_negative=0
    worst=None
    methods=Counter()
    for block in blocks:
        matrix=block["entries"]
        if failed and (len(matrix)>len(failed[0]["entries"]) or len(failed)>=limit and (not census or len(matrix)>1)):
            break
        if len(matrix)==1:
            form=matrix[0][0]
            gap=evaluate(form)
            scalar_count+=1
            if gap<0:
                scalar_negative+=1
                if worst is None or gap<worst[1]:
                    worst=(block["name"],gap)
                if len(failed)<limit:
                    scale=sum(abs(exact.rat(c)*values[k]) for k,c in form.items())
                    assert scale>0
                    failed.append(block)
                    witnesses.append(dict(name=block["name"],order=1,direction={"0":"1"},quadratic_value=str(gap),
                                          rayleigh_approx=approximate(gap),absolute_term_sum=str(scale),
                                          relative_to_term_sum=str(gap/scale)))
            else:
                methods["scalar"]+=1
        else:
            rows=[[evaluate(row) for row in line] for line in matrix]
            try:
                kind=exact.psd(rows,np)
            except AssertionError:
                failed.append(block)
                witnesses.append(dict(name=block["name"],order=len(rows),**negative_direction(rows,np)))
            else:
                methods[kind]+=1
    if not failed:
        assert sum(methods.values())==len(original["blocks"])
        assert set(point)==set(original["variables"])
        assert all(evaluate(row)==0 for row in original["equations"])
    summary=dict(checked=scalar_count,negative=scalar_negative,all_scanned=scalar_count==sum(len(b["entries"])==1 for b in blocks))
    if worst:
        summary.update(most_negative_name=worst[0],most_negative_slack=str(worst[1]),
                       most_negative_slack_approx=approximate(worst[1]))
    return failed,dict(methods),witnesses,summary


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    for flag in ("model","ready","run","output"):
        parser.add_argument("--"+flag,required=True,type=Path)
    parser.add_argument("--rounds",type=int,default=3)
    parser.add_argument("--batch",type=int,default=12)
    parser.add_argument("--rank",type=int,default=96)
    parser.add_argument("--digits",type=int,default=12)
    args=parser.parse_args()
    folder=(ROOT/args.model).resolve()
    assert folder.parent==ROOT/"results/compact_distance_20261223/n9"
    def child(path):
        f=((folder/path) if len(path.parts)==1 else (ROOT/path)).resolve()
        assert f.parent==folder
        return f
    ready,run,out=map(child,(args.ready,args.run,args.output))
    assert not out.exists() and 0<=args.rounds<=24 and 1<=args.batch<=64 and 1<=args.rank<=512
    assert args.digits==0 or 6<=args.digits<=36
    names,raw,subs,paths,model_hash,source=checked_seed(folder,ready,run)
    original=conic.read_model(folder/"model.json")
    contract=gate.scientific_contract(original)
    assert contract["threshold"]==contract["upper_dimension"]==9
    assert set(subs)==set(original["variables"])
    def bindings():
        return {str(p.resolve().relative_to(ROOT)):gate.file_digest(p) for p in paths}
    pins=bindings()
    out.mkdir()
    conic.write_json(out/"source_bindings.json",pins)
    seed=dict(zip(names,raw,strict=True))
    del raw
    allowed=set(seed)|{""}
    assert all(all(k in allowed for k in row) for row in subs.values())
    blocks=sorted(original["blocks"],key=lambda b:len(b["entries"]))
    jung_row=next((b["entries"][0][0] for b in blocks if b["name"]=="all_center_nine_contact_diameter_gap"),None)
    basis=[]
    report=dict(status="NO_EXACT_FEASIBILITY_DECISION",model_sha256=model_hash,source=source,
                digits=args.digits,attempts=[],accepted_bounds_changed=False,source_bindings=pins)
    if "native_margin" in source:
        report["native_margin"]=source["native_margin"]
    def append_log(event):
        with (out/"progress.jsonl").open("a") as stream:
            stream.write(json.dumps(conic.plain(event))+"\n")
        print("Face recovery",event.get("round","saved vector"),"diameter deficit",
              event["endpoint"]["diameter_deficit_approx"],"scalar violations",
              event["scalar_checks"]["negative"],"among",event["scalar_checks"]["checked"],
              "worst",event["scalar_checks"].get("most_negative_slack_approx"),
              "failed cones",event["failed"],flush=True)
    if args.digits:
        den=10**args.digits
        rounded={k:Q(round(v*den),den) for k,v in seed.items()}
        if rounded!=seed:
            point={k:conic.value(row,seed) for k,row in subs.items()}
            failed,_,witnesses,summary=inspect(original,blocks,point,args.batch,census=True)
            event=dict(endpoint=endpoint_diagnostics(point,jung_row),failed=[b["name"] for b in failed],
                       original_cone_witnesses=witnesses,scalar_checks=summary)
            report["unrounded_saved_vector"]=event
            append_log(event)
            if failed:
                seed=rounded
            del point
        del rounded
    for iteration in range(args.rounds+1):
        free=faces.project(seed,basis,conic)
        point={k:conic.value(row,free) for k,row in subs.items()}
        failed,methods,witnesses,summary=inspect(original,blocks,point,args.batch,census=iteration==0)
        entry=dict(round=iteration,face_rank=len(basis),failed=[b["name"] for b in failed],checks=methods,
                   endpoint=endpoint_diagnostics(point,jung_row),original_cone_witnesses=witnesses,scalar_checks=summary)
        if not failed:
            path=out/"original_point.exact.json"
            conic.write_json(path,point)
            saved={k:Q(v) for k,v in json.loads(path.read_bytes()).items()}
            rejections,replay,_,_=inspect(original,blocks,saved,1)
            assert not rejections and saved==point and replay==methods
            report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE",point_sha256=conic.digest_bytes(conic.canonical(saved)),
                          original_equations=len(original["equations"]),original_cones=len(blocks),methods=replay)
        elif iteration<args.rounds:
            before=len(basis)
            selected=[]
            for block in failed:
                for label,cluster in faces.candidate_faces(block,point,conic,spectral=True):
                    pulled=[feasibility.substitute(row,subs) for row in cluster]
                    trial=faces.append_cluster(basis,pulled,seed,conic,args.rank)
                    if trial is not None and len(trial)>len(basis):
                        basis=trial
                        selected.append(label)
            entry.update(selected=selected,added_rank=len(basis)-before)
        report["attempts"].append(entry)
        append_log(entry)
        if not failed or not entry.get("added_rank"):
            break
    assert bindings()==pins
    conic.write_json(out/"result.json",report)


if __name__=="__main__":
    main()
