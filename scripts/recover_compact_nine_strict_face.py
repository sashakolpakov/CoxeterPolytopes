"""Search rank-one certificates on the checked face, with replay up to the original SDP."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import os
from pathlib import Path
import shlex
import sys

import recover_compact_nine_strict_cuts as cuts
from solve_compact_distance_lp import ROOT, inherited_lock
from verify_conic_reduction_chain_20261125 import fractions


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the shared scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    p = ArgumentParser(description=__doc__)
    p.add_argument("--model",type=Path,default=cuts.FOLDER,help="Registered strict-radius dimension-nine model")
    p.add_argument("--prepared",default="pass1",help="Final fixed-point reduction directory")
    p.add_argument("--ready",default="ready",help="Export with the solver-ready receipt")
    p.add_argument("--verified",default="verified",help="Completed source-to-face replay directory")
    p.add_argument("--name",required=True)
    p.add_argument("--seconds",type=int,default=240)
    p.add_argument("--basis-seconds",type=int,default=0,help="Optional fresh one-thread HiGHS basis proposal")
    p.add_argument("--basis-from",help="Earlier face-cut run with identical or prefix-preserved LP and saved final basis")
    p.add_argument("--seed",type=Path,action="append",default=[])
    p.add_argument("--previous",type=Path,help="Earlier face-cut next_directions.json")
    p.add_argument("--replay",action="store_true")
    args = p.parse_args()
    if (not args.name.isalnum() or not 1 <= args.seconds <= 780 or args.basis_seconds < 0 or
            args.seconds+args.basis_seconds > 800 or args.basis_from and not args.basis_from.isalnum()):
        raise ValueError("Use alphanumeric directory names and a bounded native allocation")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic, cone_reduction as cr, solver_gate as gate
    from research.global_formulation import projected_lp_solver as exact, projected_soplex as native
    from research.global_formulation import projected_soplex_warm as warm, projected_soplex_append as append

    folder = args.model.resolve()
    if folder.parent!=cuts.FOLDER.parent or not all(s.isalnum() for s in (args.prepared,args.ready,args.verified)):
        raise ValueError("Use a registered dimension-nine model and its own preparation directories")
    target = folder/args.name
    model = folder/"model.json"
    compiled = folder/args.prepared/"compiled.exact.json"
    subspath = folder/args.prepared/"substitutions.exact.json"
    preparation = folder/args.prepared/"result.json"
    replay_record = folder/args.verified/"result.json"
    stages = cuts.read(preparation)["reduction_chain"]
    if not stages or (ROOT/stages[0]["source_model"]).resolve()!=model or (
            ROOT/stages[-1]["target_model"]).resolve()!=compiled:
        raise ValueError("The reduction chain does not connect the selected original and final matrices")
    stage_files=[]
    for i,stage in enumerate(stages):
        if i and stage["source_model"]!=stages[i-1]["target_model"]:
            raise ValueError("Gap in the source-to-face reduction chain")
        for field in ("proof","source_model","target_model"):
            file=(ROOT/stage[field]).resolve(strict=True)
            if not file.is_relative_to(folder):
                raise ValueError("A reduction stage belongs to another registered model")
            stage_files.append(file)
    binary = Path("/opt/homebrew/bin/soplex").resolve(strict=True)
    files = [model,compiled,subspath,preparation,replay_record,*stage_files,Path(__file__),Path(cuts.__file__),
             Path(cr.__file__),Path(conic.__file__),Path(append.__file__),Path(warm.__file__),
             Path(exact.__file__),Path(native.__file__),ROOT/"scripts/verify_conic_reduction_chain_20261125.py",
             ROOT/"scripts/solve_compact_distance_lp.py",binary]
    files.extend(args.seed)
    if args.previous:
        files.append(args.previous)
    def bindings():
        return {str(f.resolve()):gate.file_digest(f) for f in files}
    def sources():
        digest = gate.file_digest(model)
        preflight = gate.verify_native(folder/args.ready/"input.dat-s",folder/args.ready/"solver_ready.json")
        registration = gate.check_registered_input(digest,folder/"registration/result.json")
        replay = cuts.read(replay_record)
        assert preflight["frozen_input_sha256"] == replay["frozen_input_sha256"] == digest
        assert replay["status"] == "EXACT_CONIC_REDUCTION_CHAIN_VERIFIED" and replay["stages"] == len(stages)
        assert replay["all_original_coordinates_reconstructed"]
        assert replay["final_preparation_receipt_sha256"]==gate.file_digest(preparation)
        assert replay["reduction_chain_sha256"]==conic.digest_bytes(conic.canonical(stages))
        for f in (model,compiled,subspath):
            assert gate.file_digest(f) == replay["bound_artifacts"][str(f.relative_to(ROOT))]
        return dict(preflight=preflight,registration=registration["registration_sha256"],
                    original_replay_sha256=gate.file_digest(replay_record))
    initial, bound = bindings(),sources()
    original = conic.read_model(model)
    contract=gate.scientific_contract(original)
    assert contract["threshold"]==contract["upper_dimension"]==9
    reduced = conic.read_model(compiled)
    assert not reduced["equations"]
    substitutions = fractions(cuts.read(subspath))
    support = {k for k in original["variables"] if k.startswith("E_")}
    gap = cr.substitute({"":Q(1),**dict.fromkeys(support,Q(-1))},substitutions)
    extra = "E_total_certificate_coordinate"
    assert extra not in original["variables"] and extra not in reduced["variables"]
    free_energies={k:Q(1) for k in reduced["variables"] if k.startswith("E_")}
    free_energies[extra]=Q(1)
    view_gap={"":Q(1),**{k:-v for k,v in free_energies.items()}}
    eliminated_energy=conic.plus({"":Q(1)},conic.times(-1,gap),
                                  {k:-v for k,v in free_energies.items() if k!=extra})
    special, = (i for i,b in enumerate(reduced["blocks"]) if b["name"] == cuts.RADIUS)
    block = reduced["blocks"][special]
    assert block["entries"] == [[gap,{"":Q(1)}],[{"":Q(1)},{cuts.RADIUS:Q(1)}]]
    blocks = list(reduced["blocks"])
    blocks[special] = dict(name=cuts.RADIUS,entries=[[view_gap,{"":Q(1)}],
                                                     [{"":Q(1)},{cuts.RADIUS:Q(1)}]])
    equation = conic.plus(gap,conic.times(-1,view_gap))
    view = conic.model([*reduced["variables"],extra],blocks,[equation])
    digest = conic.digest_bytes(conic.canonical(view))
    def chain():
        base=original
        cumulative={k:{k:Q(1)} for k in original["variables"]}
        checks=[]
        for i,stage in enumerate(stages):
            tip=reduced if i==len(stages)-1 else conic.read_model(ROOT/stage["target_model"])
            assert conic.digest_bytes(conic.canonical(base))==stage["source_matrix_sha256"]
            assert conic.digest_bytes(conic.canonical(tip))==stage["target_matrix_sha256"]
            assert gate.file_digest(ROOT/stage["proof"])==stage["proof_sha256"]
            proof=fractions(cuts.read(ROOT/stage["proof"]))
            checks.append(cr.verify_pass(base,tip,proof))
            cumulative={k:cr.substitute(q,proof["substitutions"]) for k,q in cumulative.items()}
            base=tip
        assert cumulative==substitutions
        return checks
    def full_point(point):
        return {k:conic.value(row,point) for k,row in substitutions.items()}
    def replay_certificate(cert):
        # The auxiliary relation is exactly extra=1-gap. The replacement
        # strict block maps to the retained original block under this equality.
        assert cr.substitute(equation,{**{v:{v:Q(1)} for v in reduced["variables"]},
                                      extra:eliminated_energy}) == {}
        identity = cuts.check_certificate(view,cert)
        return dict(face_identity=identity,original_reduction=chain(),
                    exact_original_infeasibility_via_replayed_face_chain=True)
    if args.replay:
        if (target/"face_certificate.json").exists():
            print(replay_certificate(cuts.read(target/"face_certificate.json")),flush=True)
        else:
            point = {k:Q(v) for k,v in cuts.read(target/"original_feasible_point.json").items()}
            checked = conic.check_point(original,point)
            print("Exact original feasible point",checked["candidate_sha256"],flush=True)
        assert initial == bindings() and bound == sources()
        return

    target.mkdir()
    directions = []
    if args.previous:
        previous = cuts.read(args.previous)
        if previous["model_sha256"] != digest:
            raise ValueError("Incompatible preceding face directions")
        directions = previous["directions"]
    for path in args.seed:
        seed = cuts.read(path)
        if "primal" in seed:
            seed = seed["primal"]["values"]
        if not set(seed) <= set(original["variables"]):
            raise ValueError("Unrecognized original seed coordinate")
        point = {k:Q(seed.get(k,0)) for k in reduced["variables"]}
        point[extra] = conic.value(eliminated_energy,point)
        directions.extend(cuts.separate(view,point,conic))
    lp, zero, witnesses, indices, special = cuts.build(view,directions,conic)
    objective = {cuts.MARGIN:Q(1)}
    print("Face phase-I variables, inequalities, equalities",len(lp["variables"]),len(lp["blocks"]),
          len(lp["equations"]),flush=True)
    start = None
    if args.basis_from:
        if args.basis_seconds:
            raise ValueError("Use a previous basis or propose a fresh one")
        old = folder/args.basis_from
        previous = cuts.read(old/"result.json")
        prior = conic.read_model(old/"native/problem.exact.json")
        assert exact._digest(prior) == previous["phase_model_sha256"]
        assert exact._digest(objective) == previous["phase_objective_sha256"]
        if lp != prior:
            append._row_append(prior,lp)
        start = old/"final.bas"
        if not start.exists() or gate.file_digest(start) != previous.get("final_basis_sha256"):
            raise ValueError("No matching previous native basis")
        if previous["phase_one"]["exact_optimum_verified"]:
            append._basis_coords(start,prior,cuts.read(old/"native/result.json"))
        files.extend([start,old/"result.json",old/"native/problem.exact.json",old/"native/result.json"])
    elif args.basis_seconds:
        receipt = warm._propose(lp,objective,target,"ipm",args.basis_seconds)
        start = target/"start.bas"
        assert gate.file_digest(start) == receipt["basis_sha256"]
        conic.write_json(target/"basis_proposal.json",receipt)
        files.extend([start,target/"basis_proposal.json"])
    flags = [str(binary)]
    if start is not None:
        flags.append("--readbas="+str(start))
    flags.append("--writebas="+str(target/"final.bas"))
    shim = target/"soplex-basis"
    shim.write_text("#!/bin/sh\nexec "+shlex.join(flags)+' "$@"\n',encoding="ascii")
    shim.chmod(0o700)
    files.append(shim)
    current = bindings()
    assert all(current[k]==v for k,v in initial.items())
    report = native.solve_lp(lp,objective,seconds=args.seconds,output=target/"native",executable=shim)
    if start is not None:
        warm._basis_read(target/"native",start)
    audit = exact.verify_solution(lp,objective,report)
    summary = dict(status="NO_EXACT_ORIGINAL_SDP_DECISION",phase_one=audit,original_gate=bound,
                   phase_model_sha256=report["model_sha256"],phase_objective_sha256=report["objective_sha256"],
                   source_bindings=current,accepted_bounds_changed=False,geometric_review="pending")
    final_basis = target/"final.bas"
    if final_basis.is_file():
        log = (target/"native/solver.stdout").read_text()
        assert "Written basis information to file <"+str(final_basis)+">" in log
        summary["final_basis_sha256"] = gate.file_digest(final_basis)
    if audit["exact_dual_verified"] and Q(audit["upper_bound"])<0:
        cert,_ = cuts.recover(view,report,zero,witnesses,indices,special)
        verified = replay_certificate(cert)
        conic.write_json(target/"face_certificate.json",cert)
        summary.update(status="EXACT_ORIGINAL_INFEASIBILITY_VIA_FACE_CHAIN",original_check=verified)
    elif audit["exact_primal_verified"] and Q(audit["lower_bound"])==0:
        values = {k:Q(v) for k,v in report["primal"]["values"].items()}
        scale = values[cuts.SCALE]
        assert scale >= 1 and values[cuts.MARGIN] == 0
        point = {k:values.get(k,Q(0))/scale for k in view["variables"]}
        slack = conic.value(gap,point)
        assert slack == conic.value(view_gap,point) and slack >= 1/scale
        point[cuts.RADIUS] = 1/slack
        new = cuts.separate(view,point,conic)
        summary.update(gap=slack,new_violated_face_blocks=len(new))
        if new:
            directions.extend(new)
            conic.write_json(target/"next_directions.json",dict(model_sha256=digest,directions=directions))
        else:
            point = full_point(point)
            checked = conic.check_point(original,point)
            conic.write_json(target/"original_feasible_point.json",point)
            summary.update(status="EXACT_ORIGINAL_SDP_FEASIBLE",original_point_sha256=checked["candidate_sha256"],
                           original_equations=checked["equalities_checked"],original_cones=len(checked["blocks"]))
    assert current == bindings() and bound == sources()
    conic.write_json(target/"result.json",summary)
    print(summary["status"],audit,summary.get("new_violated_face_blocks"),flush=True)


if __name__=="__main__":
    main()
