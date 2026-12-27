"""Fit and independently check a point of the complete fixed-nine feasibility SDP.

Under the scientific watchdog use --action fit --output coneDistance1 and then
--action check --candidate coneDistance1 --output coneDistanceCheck1. Both
actions require --model. --ready and --encoding default to ready1 and encoding1.
Only the exact check can accept feasibility of the frozen relaxation.
"""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
import json
import os
from pathlib import Path
import sys
from time import monotonic

from compare_conic_solvers_20261126 import checked_encoding
from solve_compact_distance_lp import ROOT, inherited_lock
from research.global_formulation import conic, conic_backend, solver_gate as gate


def read(path):
    return json.loads(path.read_bytes())


def pin(paths):
    return {str(path.resolve().relative_to(ROOT)):gate.file_digest(path) for path in paths}


def verify_job(job,preflight):
    assert job["verified_preflight"]==preflight
    for name,record in job["source_bindings"].items():
        assert gate.file_digest(ROOT/name)==record["sha256"]


def inputs(model,ready,encoding):
    preflight=gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
    assert preflight["frozen_input_sha256"]==gate.file_digest(model/"model.json")
    gate.check_registered_input(preflight["frozen_input_sha256"],model/"registration/result.json")
    cached_job=read(encoding/"result.json")
    verify_job(cached_job,preflight)
    assert set(cached_job["encoding_file_sha256"])=={"A.npz","vectors.npz","layout.json"}
    cached,full_layout=checked_encoding(encoding,preflight)
    data,layout=conic_backend.original_feasibility(cached,full_layout)
    paths=[Path(__file__),Path(conic.__file__),Path(conic_backend.__file__),Path(gate.__file__),
           ROOT/"scripts/compare_conic_solvers_20261126.py",ROOT/"scripts/repair_compact_native_active_faces.py",
           ROOT/"scripts/solve_compact_distance_lp.py",model/"model.json",model/"registration/result.json",
           ready/"solver_ready.json",ready/"equilibrated.exact.json",ready/"equilibrated_substitutions.exact.json",
           encoding/"result.json",*(encoding/name for name in cached_job["encoding_file_sha256"])]
    return preflight,data,layout,paths


def native_start(run,preflight,cols):
    import numpy as np
    job=read(run/"result.json")
    verify_job(job,preflight)
    meta=read(run/"native_metadata.json")
    assert meta["preflight_check"]==preflight and meta["input_sha256"]==preflight["native_input_sha256"]
    result=run/"native.result"
    checkpoint=job["checkpoint"]
    assert checkpoint["complete_free_vector_and_both_cone_arrays"]
    assert checkpoint["file_sha256"]==gate.file_digest(result)
    raw,phase=conic.native_vector(result)
    assert phase==checkpoint["native_phase"] and len(raw)==cols+1==checkpoint["free_variables"]
    assert raw.pop()==Fraction(checkpoint["native_common_margin"])
    x=np.array(raw,dtype=np.float64)
    assert np.isfinite(x).all()
    return x,[run/"result.json",run/"native_metadata.json",result]


class ProductCone:
    """Projection residual in the database's isometric upper-triangle packing."""

    def __init__(self,layout,rows):
        import numpy as np
        assert not layout.get("zero_cones",0)
        self.scalar=layout["scalar_cones"]
        self.blocks=[]
        grouped=defaultdict(list)
        cursor=self.scalar
        for n in layout["PSD_sizes"]:
            end=cursor+n*(n+1)//2
            self.blocks.append(slice(cursor,end))
            grouped[n].append(cursor)
            cursor=end
        assert cursor==rows
        self.groups=[]
        for n,starts in grouped.items():
            i,j=np.triu_indices(n)
            unpack=np.where(i==j,1.,1/np.sqrt(2.))
            # Bound each temporary symmetric array on a large family of blocks.
            batch=max(1,262144//(n*n))
            for offset in range(0,len(starts),batch):
                starts_array=np.array(starts[offset:offset+batch])
                indices=starts_array[:,None]+np.arange(len(i))[None,:]
                self.groups.append((n,i,j,unpack,indices))

    def residual(self,s,details=False):
        import numpy as np
        residual=np.empty_like(s)
        scalar=s[:self.scalar]
        residual[:self.scalar]=np.minimum(scalar,0.)
        info={}
        if details:
            info=dict(minimum_scalar=float(scalar.min()) if len(scalar) else None,
                      negative_scalars=int(np.count_nonzero(scalar<0)),minimum_psd_eigenvalue=None,
                      negative_psd_blocks=0,negative_psd_eigenvalues=0)
        for n,i,j,unpack,indices in self.groups:
            upper=s[indices]*unpack
            matrices=np.empty((len(indices),n,n))
            matrices[:,i,j]=upper
            matrices[:,j,i]=upper
            eig,vectors=np.linalg.eigh(matrices)
            bad=eig[:,0]<0
            if details:
                low=float(eig[:,0].min())
                old=info["minimum_psd_eigenvalue"]
                info["minimum_psd_eigenvalue"]=low if old is None else min(low,old)
                info["negative_psd_blocks"]+=int(np.count_nonzero(bad))
                info["negative_psd_eigenvalues"]+=int(np.count_nonzero(eig<0))
            residual[indices]=0.
            if np.any(bad):
                v=vectors[bad]
                neg=np.minimum(eig[bad],0.)
                residual_matrices=(v*neg[:,None,:])@v.swapaxes(1,2)
                residual[indices[bad]]=residual_matrices[:,i,j]/unpack
        if details:
            info["distance_squared"]=float(residual@residual)
        return residual,info


def projection_control():
    import numpy as np
    unit=np.sqrt(2.)
    cone=ProductCone(dict(scalar_cones=2,PSD_sizes=[2,2]),8)
    s=np.array([-3.,4.,0.,2*unit,0.,1.,unit,1.])
    expected=np.array([-3.,0.,-1.,unit,-1.,0.,0.,0.])
    residual,_=cone.residual(s)
    assert np.allclose(residual,expected,rtol=0,atol=1e-12) and abs(residual@residual-13)<1e-12
    # Along -e0 the derivative of half the squared distance is +3.
    def objective(t):
        p=s.copy()
        p[0]-=t
        r,_=cone.residual(p)
        return (r@r)/2
    derivative=(objective(1e-5)-objective(-1e-5))/(2e-5)
    assert abs(derivative+residual[0])<1e-8
    return {"negative_matrix_eigenvalue":-2,"total_squared_distance":13,"directional_derivative":3}


def scaling(A,b,cone):
    import numpy as np
    # Use one positive scale on all packed entries of each matrix. Their RMS
    # accounts for its packed dimension without changing the PSD cone.
    row_sq=np.asarray(A.multiply(A).sum(axis=1)).ravel()+b*b
    for block in cone.blocks:
        row_sq[block]=np.mean(row_sq[block])
    def inverse_norm(squares):
        # A zero row or column is retained at unit scale. Clipping a scale
        # leaves it strictly positive and never zeros a nonzero coefficient.
        scale=np.ones_like(squares)
        pos=squares>0
        scale[pos]=np.clip(1/np.sqrt(squares[pos]),1e-12,1e12)
        return scale
    row_scale=inverse_norm(row_sq)
    weighted=A.multiply(row_scale[:,None]).tocsc()
    col_scale=inverse_norm(np.asarray(weighted.multiply(weighted).sum(axis=0)).ravel())
    balanced=weighted.multiply(col_scale[None,:]).tocsr()
    assert balanced.nnz==A.nnz and np.isfinite(balanced.data).all() and np.all(balanced.data!=0)
    return balanced,row_scale,col_scale


class Deadline(Exception):
    pass


def fit(data,layout,seed,out,seconds,iterations):
    import numpy as np
    import scipy
    from scipy.optimize import minimize
    A,b=data["A"],data["b"]
    assert not np.any(data["c"])
    cone=ProductCone(layout,len(b))
    balanced,rows,columns=scaling(A,b,cone)
    transpose=balanced.transpose()
    affine=b-A@seed
    _,initial=cone.residual(affine,True)
    base=rows*affine
    start_residual,initial_scaled=cone.residual(base,True)
    best_loss=float(start_residual@start_residual)/2
    initial_loss=best_loss
    normalizer=initial_loss if initial_loss>0 else 1.
    best=np.zeros_like(seed)
    calls=0
    start=monotonic()
    next_log=start
    def objective(y):
        nonlocal calls,best_loss,best,next_log
        if monotonic()-start>=seconds:
            raise Deadline
        residual,_=cone.residual(base-balanced@y)
        loss=float(residual@residual)/2
        grad=-(transpose@residual)
        if not np.isfinite(loss) or not np.isfinite(grad).all():
            raise FloatingPointError("Nonfinite cone distance or gradient")
        if loss<best_loss:
            best_loss=loss
            best=y.copy()
        calls+=1
        now=monotonic()
        if now>=next_log:
            event=dict(evaluations=calls,seconds=now-start,weighted_loss=loss,best_weighted_loss=best_loss,
                       weighted_gradient_inf_norm=float(np.max(np.abs(grad))))
            with (out/"iterations.jsonl").open("a") as stream:
                stream.write(json.dumps(event)+"\n")
            print("Complete-cone fit",event,flush=True)
            next_log=now+15
        return loss/normalizer,grad/normalizer
    stop="initial weighted distance zero"
    count=None
    if initial_loss:
        try:
            opt=minimize(objective,best,method="L-BFGS-B",jac=True,
                         options=dict(maxiter=iterations,maxfun=4*iterations,maxcor=12,maxls=30,ftol=0.,gtol=1.e-13))
            stop=str(opt.message)
            count=int(opt.nit)
        except Deadline:
            stop="bounded optimization time elapsed"
    x=seed+columns*best
    assert np.isfinite(x).all()
    # Re-evaluate in unshifted original coordinates to catch cancellation during
    # conversion from the balanced increment to the stored binary64 point.
    actual=b-A@x
    _,final_scaled=cone.residual(rows*actual,True)
    if final_scaled["distance_squared"]>initial_scaled["distance_squared"]:
        x=seed
        actual=affine
        final_scaled=initial_scaled
        stop+="; retained initial point after original-coordinate replay"
    _,final=cone.residual(actual,True)
    report=dict(stop=stop,optimizer_iterations=count,evaluations=calls,optimization_seconds=monotonic()-start,
                requested_seconds=seconds,maximum_iterations=iterations,initial_original=initial,final_original=final,
                initial_weighted=initial_scaled,final_weighted=final_scaled,
                best_shifted_weighted_loss=best_loss,normalizer=normalizer,
                row_scale_range=[float(rows.min()),float(rows.max())],
                column_scale_range=[float(columns.min()),float(columns.max())],
                numpy_version=np.__version__,scipy_version=scipy.__version__)
    return x,report


def check_candidate(folder,ready,out,candidate,job,cols):
    import numpy as np
    import repair_compact_native_active_faces as recovery
    saved=candidate/"candidate.npz"
    assert gate.file_digest(saved)==job["candidate_sha256"]
    names=recovery.variable_order(ready/"equilibrated.exact.json")
    assert len(set(names))==len(names)==cols
    assert job["coordinate_order_sha256"]==conic.digest_bytes(conic.canonical(names))
    with np.load(saved,allow_pickle=False) as point:
        assert point.files==["x"]
        x=point["x"]
        assert x.shape==(cols,) and x.dtype==np.float64 and np.isfinite(x).all()
        free={k:Fraction.from_float(float(v)) for k,v in zip(names,x,strict=True)}
    maps=read(ready/"equilibrated_substitutions.exact.json")
    compiled={k:{s:Fraction(c) for s,c in row.items()} for k,row in maps.items()}
    del maps
    original=conic.read_model(folder/"model.json")
    contract=gate.scientific_contract(original)
    assert contract["threshold"]==contract["upper_dimension"]==9 and set(compiled)==set(original["variables"])
    point={k:conic.value(row,free) for k,row in compiled.items()}
    del compiled,free
    blocks=sorted(original["blocks"],key=lambda k:len(k["entries"]))
    failed,methods,witnesses,summary=recovery.inspect(original,blocks,point,16,census=True)
    jung=next((b["entries"][0][0] for b in blocks if b["name"]=="all_center_nine_contact_diameter_gap"),None)
    report=dict(status="POINT_REJECTED_BY_EXACT_ORIGINAL_CONSTRAINTS" if failed else "EXACT_ORIGINAL_SDP_FEASIBLE",
                endpoint=recovery.endpoint_diagnostics(point,jung),scalar_checks=summary,
                checks=methods,failed=[b["name"] for b in failed],original_cone_witnesses=witnesses)
    if not failed:
        report["original_equations"]=len(original["equations"])
        report["original_cones"]=len(blocks)
        path=out/"original_point.exact.json"
        conic.write_json(path,point)
        reloaded={k:Fraction(v) for k,v in read(path).items()}
        again,checks,_,_=recovery.inspect(original,blocks,reloaded,1)
        assert reloaded==point and not again and methods==checks
        report["original_point_sha256"]=gate.file_digest(path)
    return report


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Run under the shared scientific watchdog with assertions enabled")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--action",required=True,choices=["fit","check"])
    parser.add_argument("--model",required=True,type=Path)
    parser.add_argument("--ready",default="ready1")
    parser.add_argument("--encoding",default="encoding1")
    parser.add_argument("--warm",help="Completed native checkpoint, defaults to native3 if complete, else native1")
    parser.add_argument("--seconds",type=int,default=400)
    parser.add_argument("--iterations",type=int,default=600)
    parser.add_argument("--output",required=True)
    parser.add_argument("--candidate")
    args=parser.parse_args()
    folder=(ROOT/args.model).resolve()
    assert folder.parent==ROOT/"results/compact_distance_20261223/n9"
    def child(name):
        path=(folder/name).resolve()
        assert path.parent==folder
        return path
    ready,encoding,out=map(child,(args.ready,args.encoding,args.output))
    assert not out.exists() and 5<=args.seconds<=720 and 1<=args.iterations<=10000
    checked,data,layout,paths=inputs(folder,ready,encoding)
    rows,cols=data["A"].shape
    spec=dict(layout=layout,shape=[rows,cols],nonzeros=data["A"].nnz,mode="original")
    control=projection_control()
    if args.action=="fit":
        import numpy as np
        from repair_compact_native_active_faces import variable_order
        assert not args.candidate
        warm_name=args.warm
        if warm_name is None:
            third=folder/"native3/result.json"
            complete=third.exists() and read(third).get("checkpoint",{}).get("complete_free_vector_and_both_cone_arrays") is True
            warm_name="native3" if complete else "native1"
        warm=child(warm_name)
        seed,warm_sources=native_start(warm,checked,cols)
        paths.extend(warm_sources)
        names=variable_order(ready/"equilibrated.exact.json")
        assert len(names)==len(set(names))==cols
        pins=pin(paths)
        out.mkdir()
        conic.write_json(out/"problem.json",spec)
        x,search=fit(data,layout,seed,out,args.seconds,args.iterations)
        saved=out/"candidate.npz"
        np.savez_compressed(saved,x=x)
        report=dict(status="FULL_CONE_DISTANCE_CANDIDATE_REQUIRES_ORIGINAL_CHECK",
                    method="weighted squared distance to complete original product cone, L-BFGS-B",
                    search=search,warm_checkpoint=warm.name,candidate_sha256=gate.file_digest(saved),
                    coordinate_order_sha256=conic.digest_bytes(conic.canonical(names)),
                    spec_sha256=gate.file_digest(out/"problem.json"))
    else:
        assert args.candidate and not args.warm
        candidate=child(args.candidate)
        job=read(candidate/"result.json")
        assert job["status"]=="FULL_CONE_DISTANCE_CANDIDATE_REQUIRES_ORIGINAL_CHECK"
        assert job["verified_preflight"]==checked and job["projection_control"]==control
        assert job["spec_sha256"]==gate.file_digest(candidate/"problem.json") and read(candidate/"problem.json")==spec
        _,warm_sources=native_start(child(job["warm_checkpoint"]),checked,cols)
        assert job["source_sha256"]==pin(paths+warm_sources)
        paths.extend([*warm_sources,candidate/"result.json",candidate/"problem.json",candidate/"candidate.npz",
                      ROOT/"scripts/verify_compact_endpoint_primal_and_price.py"])
        pins=pin(paths)
        del data,layout,spec
        out.mkdir()
        report=check_candidate(folder,ready,out,candidate,job,cols)
        report["candidate_sha256"]=job["candidate_sha256"]
    assert pin(paths)==pins
    report.update(verified_preflight=checked,projection_control=control,source_sha256=pins,accepted_bounds_changed=False)
    conic.write_json(out/"result.json",report)
    print(report["status"],flush=True)


if __name__=="__main__":
    main()
