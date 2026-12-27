"""Recover joint moments using locally scaled projection on the pure exceptional section."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
from time import monotonic
import gc
import json
import os
import sys
import fit_compact_full_e8 as full
from fit_compact_full_e8 import FULL,ETA,PAIR,RADIUS,ROOT,inherited_lock,read,pack,restrict,complete


def local(packed,seed,args,fit,log,ordered):
    """Alternate affine and cone reflections in a metric adapted to the previous candidate."""
    import numpy as np
    import scipy.sparse as sp
    from scipy.sparse.linalg import splu

    raw,rhs,unit,cone=packed
    A,rows,col=fit.scaling(raw,rhs,cone)
    base=(rhs-raw@seed)*rows
    _,initial=cone.residual(base,True)
    best=initial
    xbest=np.zeros_like(seed)
    m=cone.scalar
    n=len(seed)
    byrow={sl.start:ordered[j+m] for j,sl in enumerate(cone.blocks)}
    def state(s,save=False):
        scores=s[:m]
        ids=np.argsort(scores)
        weak=[(ordered[i],float(scores[i])) for i in ids if scores[i]<1.e-10]
        psds=[]
        congruence=np.ones(len(s))
        # A cone with substantial margin plays almost no role in the local projection.
        # Keep every row in the affine system, including dormant ones.
        wt=np.clip(5.e-7/np.maximum(s,1.e-30),.01,1.)
        for size,i,j,u,p in cone.groups:
            matrices=np.empty((len(p),size,size))
            matrices[:,i,j]=matrices[:,j,i]=s[p]*u
            vals=np.linalg.eigvalsh(matrices)
            for a,M,ev in zip(p,matrices,vals):
                if ev[0]<1.e-8:
                    psds.append((byrow[int(a[0])],size,float(ev[0]),int((ev<0).sum()),
                                 float(np.min(M.diagonal())),float(np.max(M.diagonal()))))
                diag=np.maximum(M.diagonal(),1.e-14)
                # A diagonal congruence acts on the entire symmetric slack, including its constant.
                d=np.clip(np.sqrt(np.median(diag)/diag),1./25.,25.)
                congruence[a]=d[i]*d[j]
                wt[a]=np.clip(5.e-7/max(1.e-30,ev[0]),.01,1.)
        if save:
            log("contact",scalars=weak[:8],scalar_count=len(weak),blocks=sorted(psds,key=lambda x:x[2])[:6])
        return wt,congruence,dict(scalars=weak,blocks=psds)
    start=monotonic()
    history=[]
    next_log=start
    anchor=base
    steps=0
    for phase in range(4):
        if best["distance_squared"]==0 or monotonic()-start>=args.seconds:
            break
        anchor=base-A@xbest
        wt,cg,details=state(anchor,True)
        history.append(details)
        # Phase changes alter only the search metric. The last pass uses ordinary cone distance.
        if phase in (0,2):
            wt=wt*cg
        if phase==2:
            wt[:m]*=.2
        if phase==3:
            wt=wt**.5
        B=A.multiply(wt[:,None]).tocsr()
        gram=(B.T@B).tocsc()
        scale=np.maximum(np.asarray(gram.diagonal()),1.e-11)
        gram=gram+sp.diags(scale*1.e-11,format="csc")
        lu=splu(gram,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.,options={"SymmetricMode":True})
        trans=B.transpose()
        delta=xbest.copy()
        offset=base*wt
        slack=offset-B@delta
        z=slack.copy()
        shift=args.shift*(1.,.05,.005,0.)[phase]
        for j in range(args.iterations//4):
            now=monotonic()
            if now-start>args.seconds*(phase+1)/4:
                break
            r,_=cone.residual(z-shift*unit)
            delta+=lu.solve(trans@(slack-z+2*r))
            slack=offset-B@delta
            z+=1.5*(slack-z+r)
            steps+=1
            if j%12==0 or now>=next_log:
                _,info=cone.residual(base-A@delta,True)
                if info["distance_squared"]<best["distance_squared"]:
                    xbest=delta.copy()
                    best=info
                if now>=next_log:
                    log("fit",iteration=steps,phase=phase,shift=shift,best=best,loss=info["distance_squared"])
                    next_log=now+15
                if best["distance_squared"]==0:
                    break
        del lu,trans,B,gram
    strongest=seed+col*xbest
    assert np.isfinite(strongest).all()
    _,unscaled=cone.residual(rhs-raw@strongest,True)
    _,_,final=state((rhs-raw@strongest)*rows,True)
    log("proposal",iterations=steps,best=best,unscaled=unscaled)
    return strongest,dict(initial_scaled=initial,best_scaled=best,final_unscaled=unscaled,
                         diagnostics=history,final_diagnostics=final,iterations=steps)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0, str(ROOT))
    sys.set_int_max_str_digits(300000)
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="pureE8Local1")
    parser.add_argument("--target", type=Q, help="Optional fixed diameter deficit, e.g. 1/400")
    parser.add_argument("--resume", default="pureE8Full1", help="Previous output directory within contactJung1sdp")
    parser.add_argument("--seconds", type=int, default=190)
    parser.add_argument("--iterations", type=int, default=16000)
    parser.add_argument("--shift", type=float, default=2.e-11)
    args = parser.parse_args()
    assert args.target is None or 0 < args.target <= ETA
    assert 1 <= args.iterations <= 100000 and 1 <= args.seconds <= 600 and 0 <= args.shift <= 1.
    out = (FULL / args.output).resolve()
    assert out.parent == FULL and not out.exists()
    started = monotonic()
    out.mkdir()

    def log(stage, **kw):
        record = dict(stage=stage, elapsed=monotonic() - started, **kw)
        with (out / "progress.jsonl").open("a") as stream:
            stream.write(json.dumps(record) + "\n")
        print(record, flush=True)

    import numpy as np
    import fit_compact_cone_distance as fit
    import repair_compact_native_active_faces as repair
    from research.global_formulation import conic, solver_gate as gate, cone_reduction as cr

    ready = FULL / "ready1"
    pre, data, layout, paths = fit.inputs(FULL, ready, FULL / "encoding1")
    matrix = ready / "equilibrated.exact.json"
    mapfile = ready / "equilibrated_substitutions.exact.json"
    names = repair.variable_order(matrix)
    assert data["A"].shape[1] == len(names) == 32858
    assert layout["scalar_cones"] + len(layout["PSD_sizes"]) == 79846
    del data, layout
    digest = pre["frozen_input_sha256"]
    assert digest == read(FULL / "result.json")["model_sha256"]
    bound = read(ready / "solver_ready.json")["bound_artifacts"]
    for path in (matrix, mapfile, FULL / "registration/result.json", FULL / "model.json"):
        assert bound[str(path.relative_to(ROOT))] == gate.file_digest(path)
    source = FULL / "fixedPureE8Fibre1"
    seedfile = source / "linear_point_1_cuts128.exact.json"
    manifest = source / "source.json"
    receipt = source / "original_check_1_128.json"
    check = read(receipt)
    assert read(manifest)["preflights"][FULL.name] == pre
    assert check["source_manifest_sha256"] == gate.file_digest(manifest)
    assert check["status"] == "EXACT_FIXED_SCALAR_FIBRE_LINEAR_FEASIBLE"
    assert check["full_sdp_feasibility_verified"] is False
    assert check["rounds"][-1]["point_sha256"] == gate.file_digest(seedfile)
    paths.extend([Path(__file__),Path(full.__file__), Path(cr.__file__), Path(cr.feasibility.__file__),
                  Path(repair.exact.__file__), ROOT / "scripts/register_compact_edge_dominance.py",
                  FULL / "result.json", ready / "input.dat-s", seedfile, manifest, receipt])
    if args.resume:
        resume = (FULL / args.resume).resolve()
        assert resume.parent == FULL
        paths.extend([resume / "candidate.json", resume / "active_candidate.npz"])
    pins = fit.pin(paths)
    log("verified", digest=digest)
    maps = {k: {n: Q(v) for n, v in f.items()} for k, f in read(mapfile).items()}
    reduced, sub, updates, moments, deferred = restrict(matrix, names, maps, args.target, conic, cr, log)
    active = reduced["variables"]
    identity = dict(verified_preflight=pre, target=str(args.target) if args.target else None,
                    active_order_sha256=conic.digest_bytes(conic.canonical(active)))
    if args.resume:
        meta = read(resume / "candidate.json")
        assert all(meta[k] == v for k, v in identity.items())
        assert meta["candidate_sha256"] == gate.file_digest(resume / "active_candidate.npz")
        with np.load(resume / "active_candidate.npz", allow_pickle=False) as archive:
            seed = archive["x"]
    else:
        raw = read(seedfile)
        assert raw.keys() == maps.keys()
        assert all(k in maps[k] and maps[k].keys() <= {"", k} for k in active)
        seed = np.array([float((Q(raw[k]) - maps[k].get("", 0)) / maps[k][k]) for k in active])
        del raw
    assert seed.shape == (len(active),) and np.isfinite(seed).all()
    ordered = [b["name"] for b in sorted(reduced["blocks"],key=lambda b:len(b["entries"]))]
    packed = pack(reduced, fit)
    del reduced
    gc.collect()
    result, fit_info = local(packed, seed, args, fit, log, ordered)
    del packed
    gc.collect()
    saved = out / "active_candidate.npz"
    np.savez_compressed(saved, x=result)
    candidate = dict(**identity, candidate_sha256=gate.file_digest(saved), numerical_fit=fit_info,
                     source_sha256=pins, fit_seconds=args.seconds, iteration_limit=args.iterations,
                     initial_shift=args.shift, scientific_model_changed=False)
    conic.write_json(out / "candidate.json", candidate)
    exact = {k: Q.from_float(float(v)) for k, v in zip(active, result, strict=True)}
    free = {k: conic.value(q, exact) for k, q in updates.items()}
    completion = complete(free, moments, deferred, conic)
    prepared = {k: conic.value(q, free) for k, q in sub.items()}
    point = {k: conic.value(q, prepared) for k, q in maps.items()}
    assert point["N_D9"] == point["N_B9"] == 0 and point["N_E8"] == point["N_A1"] == 1
    deficit = 1 - sum(v for k, v in point.items() if k.startswith("E_"))
    assert deficit == point[PAIR + "1_1"] == completion["deficit"]
    assert args.target is None or deficit == args.target
    log("original", deficit=float(deficit), failed_deferred=list(completion["failed_deferred_blocks"]))
    model = conic.read_model(FULL / "model.json")
    blocks = sorted(model["blocks"], key=lambda b: len(b["entries"]))
    assert len(blocks) == 237293 and len(model["equations"]) == 17249
    assert set(point) == set(model["variables"]) and len(point) == 54369
    assert all(conic.value(row, point) == 0 for row in model["equations"])
    failed, counts, witnesses, scalars = repair.inspect(model, blocks, point, 16, census=True)
    report = dict(**candidate, status="NO_EXACT_PURE_E8_FEASIBILITY_DECISION", completion=completion,
                  original_model_sha256=digest, original_cones=len(blocks), original_equations=len(model["equations"]),
                  scalar_check=scalars, checks=counts, witnesses=witnesses, accepted_bounds_changed=False)
    if not failed:
        assert not completion["failed_deferred_blocks"] and 0 < deficit <= ETA
        assert point[RADIUS] * deficit >= 1
        saved = out / "original_point.exact.json"
        conic.write_json(saved, point)
        again = {k: Q(v) for k, v in read(saved).items()}
        assert again == point and all(conic.value(row, again) == 0 for row in model["equations"])
        failed, recount, _, _ = repair.inspect(model, blocks, again, 1)
        assert not failed and recount == counts and sum(counts.values()) == len(blocks)
        report.update(status="EXACT_ORIGINAL_SDP_FEASIBLE", original_point_sha256=gate.file_digest(saved),
                      reloaded_original_checked=True, deficit=deficit, radius=point[RADIUS])
    assert fit.pin(paths) == pins
    conic.write_json(out / "result.json", report)
    log("done", status=report["status"], negative_scalars=scalars["negative"])


if __name__ == "__main__":
    main()
