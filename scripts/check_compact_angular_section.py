"""Check the two partitions of one common perpendicular section."""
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
    from research.global_formulation import compact_angular_section as ext,solver_gate as gate,conic
    import check_compact_wall_example as fixture
    checks=json.loads(args.controls.read_bytes())
    assert checks["status"]=="SIMPLEX_RETURNS_CHECKED"
    assert all(gate.file_digest(ROOT/k)==v for k,v in checks["source_bindings"].items())
    files=[__file__,args.controls,ext.__file__,ext.DESCRIPTION,*checks["source_bindings"]]
    def bind():
        return {str((ROOT/k).relative_to(ROOT)):gate.file_digest(ROOT/k) for k in files}
    parents=ROOT/"results/compact_dirctrl1_data_20261223.json"
    extra=json.loads(parents.read_bytes())
    assert extra["status"]=="DIRECTION_MEASUREMENTS_PASSED"
    assert all(gate.file_digest(ROOT/k)==v for k,v in extra["source_bindings"].items())
    files.extend([parents,*extra["source_bindings"]])
    before=bind()
    assert not args.output.exists()
    count=ext.measured(fixture)
    print("Section incidences",count,flush=True)
    stats=[]
    for n in range(8,11):
        r=ext.domain(n)
        print({k:v for k,v in r.items() if k!="illustration"},flush=True)
        stats.append(r)
    assert bind()==before
    conic.write_json(args.output,dict(status="TWO_SIDED_SECTIONS_CHECKED",source_bindings=before,
        measured=count,domains=stats,geometric_review="pending",optimization_performed=False,accepted_bounds_changed=False))


if __name__=="__main__":
    main()
