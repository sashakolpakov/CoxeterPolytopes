"""Search the scalar and diagonal certificate multipliers of the registered H9 SDP.

Use the verified substitutions. Check any positive-deficit LP witness against
every original equation and cone. This diagnostic never changes the SDP.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    from research.global_formulation import conic, cone_reduction as cr, solver_gate as gate
    from research.global_formulation import projected_lp_solver as exact, projected_soplex
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verified", default="verified1")
    parser.add_argument("--out", default="linear1")
    parser.add_argument("--seconds", type=int, default=180)
    args = parser.parse_args()
    home = ROOT/"results/compact_distance_20261223/n9/pureOpenings1sdp"
    out = (home/args.out).resolve()
    assert out.parent==home and not out.exists() and 0<args.seconds<=600
    ready = home/"ready1"
    checked = gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
    def read(file):
        return json.loads(file.read_bytes())
    verify = home/args.verified/"result.json"
    proof = read(verify)
    assert proof["status"]=="EXACT_CONIC_REDUCTION_CHAIN_VERIFIED"
    assert proof["all_original_coordinates_reconstructed"] and proof["presolve_fixed_point"]
    model_path = home/"model.json"
    sha = gate.file_digest(model_path)
    assert sha==proof["frozen_input_sha256"]==checked["frozen_input_sha256"]
    gate.check_registered_input(sha, home/"registration/result.json")
    substitutions, = [ROOT/k for k in proof["bound_artifacts"] if k.endswith("/substitutions.exact.json")]
    assert gate.file_digest(substitutions)==proof["bound_artifacts"][str(substitutions.relative_to(ROOT))]
    paths = [Path(__file__).resolve(), model_path, substitutions, verify, home/"registration/result.json",
             ready/"solver_ready.json", ROOT/"scripts/solve_compact_distance_lp.py"]
    paths.extend(Path(m.__file__) for m in (conic,cr,gate,exact,projected_soplex))
    pins={str(p.relative_to(ROOT)):gate.file_digest(p) for p in paths}
    original=conic.read_model(model_path)
    maps={k:{name:Q(value) for name,value in row.items()} for k,row in read(substitutions).items()}
    assert maps.keys()==set(original["variables"])
    free=[v for v in original["variables"] if maps[v]=={v:1}]
    assert all(cr.substitute(row,maps)=={} for row in original["equations"])
    delta={"":Q(1), **{k:Q(-1) for k in original["variables"] if k.startswith("E_")}}
    objective=cr.substitute(delta,maps)
    seen=set()
    blocks=[]
    counts=Counter()
    for i,b in enumerate(original["blocks"]):
        for j,line in enumerate(b["entries"]):
            counts["scalar" if len(line)==1 else "matrix_diagonal"]+=1
            f=cr.substitute(line[j],maps)
            if not f.keys()-{""} and f.get("",0)>=0:
                counts["constant_nonnegative"]+=1
                continue
            key,_=cr.block_key([[f]])
            if key in seen:
                counts["repeated_positive_multiple"]+=1
                continue
            seen.add(key)
            blocks.append(dict(name=f"source_{i}_{j}",entries=[[f]]))
    used={k for b in blocks for k in b["entries"][0][0]} | set(objective)
    names=[k for k in free if k in used]
    lp=conic.model(names,blocks)
    out.mkdir()
    conic.write_json(out/"input.json",dict(original_sha256=sha,source_sha256=pins,
        verified_native_preflight=checked, diagnostic_lp_sha256=exact._digest(lp),
        rows=len(blocks), variables=len(names), counts=dict(counts), maximize=objective))
    print("Scalar and diagonal multiplier search",len(names),len(blocks),dict(counts),flush=True)
    work=out/"soplex"
    projected_soplex.solve_lp(lp,objective,seconds=args.seconds,output=work)
    report=read(work/"result.json")
    cert=exact.verify_solution(lp,objective,report)
    info=dict(status="DIAGONAL_CERTIFICATE_SEARCH",exact_bounds=cert,
              original_sha256=sha, lp_input_sha256=gate.file_digest(out/"input.json"),
              lp_report_sha256=gate.file_digest(work/"result.json"),accepted_bounds_changed=False,
              scientific_model_changed=False)
    if cert["exact_primal_verified"]:
        values=report["primal"]["values"]
        z={k:Q(values.get(k,"0")) for k in free}
        point={k:conic.value(row,z) for k,row in maps.items()}
        assert conic.value(delta,point)==Q(cert["lower_bound"])
        assert all(conic.value(row,point)==0 for row in original["equations"])
        failed=[]
        special={}
        for i,b in enumerate(original["blocks"]):
            M=[[conic.value(e,point) for e in row] for row in b["entries"]]
            assert all(row[j]>=0 for j,row in enumerate(M))
            if len(M)==1:
                continue
            ok=True
            try:
                conic.psd_pivots(M)
            except ValueError:
                failed.append(i)
                ok=False
            if b["name"] in ("strict_cosh_squared_radius","typed_reciprocal_arrow","pure9_pair_support"):
                special[b["name"]]=dict(matrix=M,passed=ok)
        conic.write_json(out/"witness.json",point)
        assert point=={k:Q(v) for k,v in read(out/"witness.json").items()}
        info.update(original_equations_checked=len(original["equations"]),original_blocks_checked=len(original["blocks"]),
                    scalar_and_diagonal_checks=dict(counts),negative_psd_indices=failed,
                    radius_and_pair=special,full_sdp_feasibility_verified=not failed,
                    masses={k:point[k] for k in ("N_D9","N_E8")},
                    witness_sha256=gate.file_digest(out/"witness.json"))
        if not failed:
            conic.check_point(original,point)
    assert all(gate.file_digest(ROOT/k)==h for k,h in pins.items())
    conic.write_json(out/"result.json",info)
    print(cert,"failed matrices",len(info.get("negative_psd_indices",[])) if cert["exact_primal_verified"] else None)


if __name__=="__main__":
    main()
