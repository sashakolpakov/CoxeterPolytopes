"""Check the pointwise angle and length comparison on a full rank range."""
from argparse import ArgumentParser
import os,sys,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared watchdog with assertions enabled')
    p=ArgumentParser()
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--controls",type=Path,required=True)
    args=p.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_angular_ties as model,solver_gate as gate,conic
    ext=model.t
    checks=json.loads(args.controls.read_bytes())
    assert checks["status"]=="ANGULAR_LOCAL_LIFT_PASSED" and checks["checks"]["incidences"]==1148
    def key(f):
        return str((ROOT/f).resolve().relative_to(ROOT))
    raw=json.loads(args.input.read_bytes())
    files=[args.input,*raw["source_bindings"],__file__,model.__file__,model.DESCRIPTION,args.controls,ext.__file__,ext.DESCRIPTION,*checks["source_bindings"],conic.__file__,gate.__file__]
    for module in (ext.trig,ext.trig.base,ext.trig.data,ext.pivot,ext.angle,ext.length,ext.angle.am):
        files.append(module.__file__)
        if hasattr(module,"DESCRIPTION"):
            files.append(module.DESCRIPTION)
    def bind():
        return {key(f):gate.file_digest(ROOT/f) for f in files}
    before=bind()
    assert all(before[k]==v for k,v in checks["source_bindings"].items())
    assert all(before[k]==v for k,v in raw["source_bindings"].items())
    assert not args.output.exists() and [r["n"] for r in raw["details"]]==list(range(11,32))
    assert ext.DIM0==13 and ext.DIM1==32
    assert (ROOT/args.output).resolve().parent==ROOT/"results"
    proof=ext.tail()
    print("Unbounded rank polynomial",proof,flush=True)
    details=[model.replay(block) for block in raw["details"]]
    ok=all(not u["open"] for u in details)
    assert bind()==before
    conic.write_json(args.output,dict(status="ONE_MATRIX_RULE_VERIFIED" if ok else "SUPPORTS_OPEN",
        first=11,last=31,angle_weight=1,length_weight="1/2",source_bindings=before,
        analytic_rank_check=proof,details=details,selected_range_verified=ok,
        all_path_ranks_from_thirteen=ok,
        all_ranks_after_descent_from_eleven=ok,geometric_review="pending",
        optimization_performed=False,accepted_bounds_changed=False))


if __name__=="__main__":
    main()
