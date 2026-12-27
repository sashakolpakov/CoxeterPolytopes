"""Certify the two physical singleton transports and price their homogeneous rows."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys
from check_compact_common_face_covariance import ROOT,inherited_lock,read


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic,solver_gate as gate,compact_e8_two_singleton_times as two
    from research.global_formulation import compact_e8_singleton_pair as first
    ar=ArgumentParser(description=__doc__)
    ar.add_argument("--model",choices=("edgeDominance1lp","endpointScalarGram1lp"),required=True)
    ar.add_argument("--out",type=Path,required=True)
    args=ar.parse_args()
    out=(ROOT/args.out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    folder=ROOT/"results/compact_distance_20261223/n9"/args.model
    opt=folder/"soplex/original_check.json";full=folder/"soplex/result.json"
    check=read(opt);raw=read(full)["primal"]["values"]
    assert check["exact"]["exact_optimum_verified"]
    p={k:Q(v) for k,v in raw.items()}
    ph=conic.digest_bytes(conic.canonical(p));assert ph==check["point_sha256"]
    model_sha=gate.file_digest(folder/"model.json")
    gate.check_registered_input(model_sha,folder/"registration/result.json")
    rows,constants=two.speed_rows(p)
    prices={k:conic.value(row,p) for k,row in rows.items()}
    input_files=[Path(__file__).resolve(),Path(two.__file__),Path(first.__file__),ROOT/two.NOTE,folder/"model.json",folder/"registration/result.json",
                 opt,full,*[ROOT/"research/global_formulation"/(f+".md") for f in
                 ("compact_e8_opening_rows","compact_nine_traces","compact_diameter_pair","compact_surviving_openings",
                  "compact_endpoint_scalar_gram_lp","compact_two_dotted_pairs","compact_d9_opening_rows","compact_e8_singleton_pair",
                  "compact_d9_third_edge_cap")]]
    conic.write_json(out,dict(status="EXACT_D9_E8_DOUBLE_SINGLETON_SQUARED_TIME_SPATIAL_ROWS",model_sha256=model_sha,
        point_sha256=ph,rows=rows,constants=constants,prices=prices,hexagon_control=two.polygon_control(),
        repeated_wall_control=two.repeated_pair_control(),
        accepted_bounds_changed=False,source_sha256={str(f.relative_to(ROOT)):gate.file_digest(f) for f in input_files}))
    print("Squared singleton transport",args.model,{k:float(v) for k,v in prices.items()},flush=True)


if __name__=="__main__":
    main()
