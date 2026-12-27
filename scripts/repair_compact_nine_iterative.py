"""Iteratively propose exact faces for a mixed or single-frame H9 numerical point."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from extract_compact_nine_pure import EXTRA_E8, RADIUS, STRICT, branch_rows, read
from solve_compact_distance_lp import ROOT, inherited_lock


def append_cluster(basis, forms, seed, conic, limit):
    """Extend a triangular sparse basis atomically, keeping all earlier equalities."""
    trial = list(basis)
    for source in forms:
        row = dict(source)
        for pivot, old in trial:
            if pivot in row:
                row = conic.plus(row,conic.times(-row[pivot],old))
        keys = [k for k in row if k]
        if not keys:
            if row.get("",0):
                return None
            continue
        if len(trial) == limit:
            return None
        # Prefer a unit/large coefficient and keep zero/tiny occurrences easy
        # to correct when two coefficients have equal magnitude.
        pivot = max(keys,key=lambda k:(abs(row[k]),-abs(seed[k]),k))
        trial.append((pivot,conic.times(1/row[pivot],row)))
    return trial


def project(seed,basis,conic):
    out = dict(seed)
    for pivot,row in reversed(basis):
        v = conic.value(row,out)
        out[pivot] -= v
    assert all(not conic.value(row,out) for _,row in basis)
    return out


def candidate_faces(block,point,conic,spectral=False):
    a = block["entries"]
    name = block["name"]
    if len(a) == 1:
        return [(name,[a[0][0]])] if conic.value(a[0][0],point)<0 else []
    groups = []
    for i,row in enumerate(a):
        d = conic.value(row[i],point)
        if d<0 or (d==0 and any(conic.value(item,point) for item in row)):
            groups.append((f"{name}#diagonal_{i}",[f for f in row if f]))
    if groups or not spectral:
        return groups
    # The eigenvector merely suggests a rational direction v. Its exact
    # negative quadratic value is required before proposing M*v=0.
    import numpy as np
    mat = [[conic.value(entry,point) for entry in row] for row in a]
    try:
        conic.psd_pivots(mat)
        return []
    except ValueError:
        pass
    spec,vec = np.linalg.eigh(np.asarray(mat,dtype=float))
    p = vec[:,0]
    p = p/p[np.argmax(abs(p))]
    for precision in (16,256,4096,65536,1048576):
        v = [Q(float(x)).limit_denominator(precision) for x in p]
        if sum(v[i]*v[j]*mat[i][j] for i in range(len(v)) for j in range(len(v)))>=0:
            continue
        equations = [conic.plus(*(conic.times(c,f) for c,f in zip(v,row,strict=True) if c)) for row in a]
        return [(f"{name}#rational_kernel_{precision}",[q for q in equations if q])]
    return []


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run through the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--model",type=Path,required=True)
    parser.add_argument("--point",type=Path,required=True)
    parser.add_argument("--ready",default="ready")
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--branch",choices=("mixed","D9","E8"),default="mixed")
    parser.add_argument("--rounds",type=int,default=12)
    parser.add_argument("--batch",type=int,default=14)
    parser.add_argument("--rank",type=int,default=192)
    args=parser.parse_args()
    folder=(ROOT/args.model).resolve()
    path,out=(ROOT/args.point).resolve(),(ROOT/args.output).resolve()
    ready=(folder/args.ready).resolve()
    if folder.parent!=STRICT.parent or not path.is_relative_to(folder) or ready.parent!=folder or out.parent!=folder or out.exists():
        raise ValueError("Use a registered H9 model, its original-coordinate proposal and a fresh model child")
    if not 1<=args.rounds<=40 or not 1<=args.batch<=48 or not 1<=args.rank<=512:
        raise ValueError("Use 1–40 passes, batches of 1–48 and correction rank at most 512")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_nine_traces as traces, conic, feasibility, solver_gate as gate
    files={Path(__file__),Path(conic.__file__),Path(feasibility.__file__),Path(gate.__file__),Path(traces.__file__),
           ROOT/"scripts/extract_compact_nine_pure.py",path,path.parent/"source_bindings.json"}
    origin=read(path.parent/"source_bindings.json")
    assert origin[str((folder/"model.json").relative_to(ROOT))]==gate.file_digest(folder/"model.json")
    assert all(gate.file_digest(ROOT/k)==v for k,v in origin.items())
    files.update(ROOT/k for k in origin)
    def prepared(folder,ready):
        files.update((folder/"model.json",folder/"registration/result.json",ready/"solver_ready.json",ready/"result.json",
                      ready/"equilibrated.exact.json",ready/"equilibrated_substitutions.exact.json"))
        sha=gate.file_digest(folder/"model.json")
        gate.check_registered_input(sha,folder/"registration/result.json")
        assert gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")["frozen_input_sha256"]==sha
        sub={k:{n:Q(a) for n,a in v.items()} for k,v in read(ready/"equilibrated_substitutions.exact.json").items()}
        prepared=conic.read_model(ready/"equilibrated.exact.json")
        audit=read(ready/"result.json")
        assert conic.digest_bytes(conic.canonical(prepared))==audit["prepared_matrix_sha256"]
        assert conic.digest_bytes(conic.canonical(sub))==audit["prepared_substitutions_sha256"]
        assert all(set(sub[k])=={k} for k in prepared["variables"])
        return prepared,sub
    reduced,sub=prepared(folder,ready)
    model=conic.read_model(folder/"model.json")
    assert gate.scientific_contract(model)["threshold"]==model["metadata"]["upper_dimension"]==9
    donor={k:Q(v) for k,v in read(path).items()}
    assert set(donor)==set(model["variables"])==set(sub)
    frames = set(("D9","E8"))
    def owner(k):
        tags=set(k.split("_"))
        if "D9" in tags:
            return "D9"
        if tags & {"E8","A1"} or k in EXTRA_E8:
            return "E8"
        return None
    branch={}
    if args.branch!="mixed":
        typename="D9" if args.branch=="D9" else "E8:1"
        tag=typename.replace(":","_")
        branch=branch_rows(tag)
        mass=donor[f"flow_{tag}_mass"]
        assert mass>0
        old,s=prepared(STRICT,STRICT/"unitready")
        assert set(s)==set(donor)
        assert all(owner(k) in frames or k==RADIUS for k in old["variables"])
        w={k:donor[k]/(s[k][k]*mass) if owner(k)==args.branch else Q(0) for k in old["variables"]}
        seed={k:conic.value(f,w) for k,f in s.items()}
        components,totals,_=traces.trace_forms()
        E=conic.value(totals[typename],seed)
        if args.branch=="E8":
            sis=conic.value(components["A1"],seed)
            for k,v in (("slot_0_1_1",sis),("slot_0_1_2",E-sis),("flow_E8_1_energy",E)):
                w[k]=v/s[k][k]
            seed={k:conic.value(f,w) for k,f in s.items()}
    else:
        seed=donor
        E=sum(v for k,v in seed.items() if k.startswith("E_"))
    free={k:seed[k]/sub[k][k] for k in reduced["variables"]}
    if 0<=E<1:
        free[RADIUS]=2/((1-E)*sub[RADIUS][RADIUS])
    # Substitute absent identically-zero component free coordinates. The
    # candidate radius and shared units remain free.
    fixed={k for k,v in free.items() if not v and args.branch!="mixed" and owner(k) in frames-{args.branch}}
    def drop(row):
        return {k:v for k,v in row.items() if k not in fixed}
    sub={k:drop(row) for k,row in sub.items()}
    free={k:v for k,v in free.items() if k not in fixed}
    original={**model,"equations":[*model["equations"],*branch.values()]}
    def pulled(row):
        return feasibility.substitute(row,sub)
    initial=append_cluster([],list(map(pulled,branch.values())),free,conic,args.rank)
    assert initial is not None
    def bindings():
        return {str(f.relative_to(ROOT)):gate.file_digest(f) for f in sorted(files)}
    pins=bindings()
    out.mkdir()
    conic.write_json(out/"source_bindings.json",pins)
    conic.write_json(out/"requested_branch_equations.exact.json",branch)
    report=dict(status="NO_EXACT_FEASIBILITY_DECISION",proposal_is_unverified=True,branch=args.branch,
                source_bindings=pins,accepted_bounds_changed=False,attempts=[])
    by_name={b["name"]:b for b in model["blocks"]}
    def accept(candidate,records):
        try:
            check=conic.check_point(original,candidate)
        except ValueError as exc:
            return str(exc)
        if args.branch=="mixed" and not all(candidate[k]>0 for k in ("flow_D9_mass","flow_E8_1_mass")):
            return "A branch has zero mass in the proposed mixed witness"
        dst=out/"original_point.exact.json"
        conic.write_json(dst,candidate)
        saved={k:Q(v) for k,v in read(dst).items()}
        replay=conic.check_point(original,saved)
        assert replay==check
        conic.write_json(out/"original_and_branch_check.json",replay)
        conic.write_json(out/"successful_face_proposals.exact.json",records)
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE",point_sha256=check["candidate_sha256"],
                      original_equations=len(model["equations"]),branch_equations=len(branch),
                      original_cones=len(check["blocks"]),frame_masses={k:saved[k] for k in ("flow_D9_mass","flow_E8_1_mass")})
        return None
    # A prepared pass is inexpensive. If it misses the original obstruction
    # also query the first failing original cone, including its rational
    # kernel proposal. Every plan begins independently with the same seed.
    plans=(("both","ALL",args.batch),("E8_first","E8",max(1,args.batch//2)),
           ("D9_first","D9",max(1,args.batch//2)),("one_at_a_time","ALL",1))
    if args.branch!="mixed":
        plans=(plans[0],plans[-1])
    for name,priority,quota in plans:
        basis=list(initial)
        records=[]
        for iteration in range(args.rounds+1):
            current=project(free,basis,conic)
            complete={k:conic.value(form,current) for k,form in sub.items()}
            failure=accept(complete,records)
            info=dict(plan=name,round=iteration,rank=len(basis),first_original_failure=failure)
            report["attempts"].append(info)
            with (out/"progress.jsonl").open("a") as handle:
                handle.write(json.dumps(info)+"\n")
            print(name,iteration,"rank",len(basis),failure or "exact original point",flush=True)
            if failure is None or iteration==args.rounds or len(basis)>=args.rank:
                break
            proposals=[]
            failed=by_name.get(failure.split(":")[0])
            if failed:
                for label,forms in candidate_faces(failed,complete,conic,spectral=True):
                    proposals.append((0,label,[pulled(f) for f in forms]))
            with_fixed={**dict.fromkeys(fixed,Q(0)),**current}
            for block in reduced["blocks"]:
                for label,forms in candidate_faces(block,with_fixed,conic):
                    forms=[drop(f) for f in forms]
                    weight = 1 if priority=="ALL" or priority in label.upper().split("_") else 2
                    proposals.append((weight,label,forms))
            proposals.sort(key=lambda item:(item[0],sum(len(f) for f in item[2]),item[1]))
            entered=0
            for _,label,cluster in proposals:
                if entered>=quota:
                    break
                new=append_cluster(basis,cluster,free,conic,args.rank)
                if new is None or len(new)==len(basis):
                    continue
                basis=new
                records.append(dict(round=iteration,block=label,zero_equalities=cluster))
                entered+=1
            info["proposed_clusters"]=len(proposals)
            info["accepted_clusters"]=entered
            if entered==0:
                break
        if report["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE":
            break
    assert pins==bindings()
    conic.write_json(out/"result.json",report)
    print(report["status"],flush=True)


if __name__=="__main__":
    main()
