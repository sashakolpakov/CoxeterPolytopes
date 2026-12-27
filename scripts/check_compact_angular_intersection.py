"""Verify the intersection of all minimal empty sets in a group."""
from argparse import ArgumentParser
import os,sys,json
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[1]


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the scientific watchdog')
    p=ArgumentParser()
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--controls",type=Path,required=True)
    args=p.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_angular_intersection as ext,solver_gate as gate,conic
    import check_compact_wall_example as fixture
    checks=json.loads(args.controls.read_bytes())
    assert checks["status"]=="MARKED_CARRIERS_VALIDATED"
    assert all(gate.file_digest(ROOT/k)==v for k,v in checks["source_bindings"].items())
    files=[__file__,args.controls,ext.__file__,ext.DESCRIPTION,*checks["source_bindings"]]
    def bind():
        return {str((ROOT/k).relative_to(ROOT)):gate.file_digest(ROOT/k) for k in files}
    before=bind()
    assert not args.output.exists()
    sample=fixture.example()
    count=ext.measurement(sample,fixture)
    print('Measured edges',count,flush=True)
    stats=[]
    for n in range(8,11):
        r=ext.report(n)
        print({k:v for k,v in r.items() if k!="details"},flush=True)
        stats.append(r)
    assert bind()==before
    conic.write_json(args.output,dict(status="GROUP_INTERSECTION_VERIFIED",source_bindings=before,
        measured=count,domains=stats,geometric_review="pending",optimization_performed=False,accepted_bounds_changed=False))


if __name__=="__main__":
    main()
