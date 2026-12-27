"""Join the fixed-weight angular checks and account for every intervening rank."""
from argparse import ArgumentParser
import os,sys,json
from pathlib import Path
from fractions import Fraction as Q
ROOT=Path(__file__).resolve().parents[1]


def main():
    if not __debug__ or not os.environ.get('COXETER_CHECK_OWNER'):
        raise RuntimeError('Use the shared scientific watchdog')
    p=ArgumentParser()
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_angular_gap as ext,solver_gate as gate,conic
    files=[__file__,ext.__file__,ext.DESCRIPTION,ext.bins.__file__,ext.bins.DESCRIPTION]
    def checked(stem,status):
        f=ROOT/f"results/compact_{stem}_data_20261223.json"
        x=json.loads(f.read_bytes())
        assert x["status"]==status and x["accepted_bounds_changed"] is False
        assert all(gate.file_digest(ROOT/k)==v for k,v in x["source_bindings"].items())
        files.extend([f,*x["source_bindings"]])
        return x
    first=checked("agunif1","SAME_ANGULAR_PRICES_VERIFIED")
    assert Q(first["weight"])==Q(1,2) and Q(first["bond_fraction"])==1
    assert [d["dimension"] for d in first["checks"]]==[11,12]
    assert all(Q(x["lower_bound"])>0 and Q(x["maximum"])<=1 for x in first["checks"])
    prior=checked("agtail1","SUPPORTS_OPEN")
    assert prior["angle_weight"]==1 and Q(prior["length_weight"])==Q(1,2)
    assert prior["first"]==11 and prior["last"]==31
    assert [r["n"] for r in prior["details"]]==list(range(11,32))
    assert conic.plain(ext.t.tail())==prior["analytic_rank_check"]
    def bind():
        return {str((ROOT/f).resolve().relative_to(ROOT)):gate.file_digest(ROOT/f) for f in files}
    before=bind()
    assert not args.output.exists() and (ROOT/args.output).resolve().parent==ROOT/"results"
    details=[ext.refine(d) for d in prior["details"] if d["n"]>=13]
    assert [d["n"] for d in details]==list(range(13,32))
    ok=all(not w["open"] for w in details)
    print("Same weights after minimality for all n>=11",ok,flush=True)
    assert bind()==before
    conic.write_json(args.output,dict(status="UNIFORM_COMPACT_TAIL_CHECKED" if ok else "SUPPORTS_OPEN",
        short_ranks=[11,12],angle_weight=1,length_weight="1/2",source_bindings=before,
        analytic_rank_check=prior["analytic_rank_check"],details=details,all_verified=ok,
        domain="Least compact counterexample above eight, n>=11 after both justified descents",
        geometric_review="pending",optimization_performed=False,accepted_bounds_changed=False))


if __name__=="__main__":
    main()
