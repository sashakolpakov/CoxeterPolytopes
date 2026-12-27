"""Check the transverse endpoint repair and fourth moments against the complete fixed-nine model."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_spread_d6_heights import change_core
from register_compact_prism_marked_products import CHILD as BASE, ROOT, full_replay, inherited_lock, read

TARGET = BASE.parent/"quartetBessel1sdp"
ATOMS = ROOT/"results/compact_divisor_radial_supported_covariances_20261226.json"
SPHERE = BASE.parent/"radialSphere1sdp/sphereSupported1/result.json"


def candidate(seed):
    from research.global_formulation import compact_isotropic_endpoint_repair as isotropic, solver_gate as gate

    saved = read(SPHERE)
    assert saved["status"]=="EXACT_FULL_REGISTERED_PRIMAL_WITH_FINITE_HEIGHT_SPHERE_LAW"
    assert saved["atom_input_sha256"]==gate.file_digest(ATOMS)
    cloud = read(ATOMS)
    records = [r for r in cloud["candidates"] if r["label"]==saved["chosen_label"]]
    assert len(records)==1 and len(records[0]["weights"])==52
    if len({seed["tubemark_D9_D9_m_0_l"+str(i)] for i in (0,1,2,4,5)})==1:
        spread,core_law = change_core(seed,Q(1))
    else:
        spread,core_law = seed,dict(preexisting_spread=True)
    repaired,law = isotropic.repair(spread)
    return isotropic.extend_bessel(repaired,records[0]), dict(core=core_law,endpoint=law,
                           atom_label=saved["chosen_label"],number_of_atoms=len(records[0]["weights"]))


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic, solver_gate as gate, compact_endpoint_bessel as bessel
    from research.global_formulation import compact_isotropic_endpoint_repair as isotropic
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--model",type=Path,default=TARGET)
    parser.add_argument("--seed",type=Path,default=BASE/"reducedTime1")
    parser.add_argument("--out",type=Path,required=True)
    opts=parser.parse_args()
    model,seed,out=[(ROOT/p).resolve() for p in (opts.model,opts.seed,opts.out)]
    assert out.parent==ROOT/"results" and not out.exists()
    model_path,reg=model/"model.json",model/"registration/result.json"
    digest=gate.file_digest(model_path)
    gate.check_registered_input(digest,reg)
    raw,rc=read(seed/"original_point.exact.json"),read(seed/"result.json")
    assert conic.digest_bytes(conic.canonical(raw))==rc["point_sha256"] and seed.is_relative_to(ROOT/"results")
    trial,law=candidate({k:Q(v) for k,v in raw.items()})
    forced=bessel.forced_price(trial)
    assert forced["forced_slack"]>0
    full=conic.read_model(model_path)
    assert set(trial)==set(full["variables"])
    sources=[model_path,reg,ATOMS,SPHERE,Path(__file__).resolve(),Path(isotropic.__file__).resolve(),
             Path(bessel.__file__).resolve(),seed/"original_point.exact.json",seed/"result.json",
             ROOT/"scripts/check_compact_spread_d6_heights.py",
             ROOT/"scripts/register_compact_mixed_singleton_owners.py",
             ROOT/"scripts/verify_compact_endpoint_primal_and_price.py",
             ROOT/"research/global_formulation/compact_isotropic_endpoint_repair.md"]
    pins={str(p.relative_to(ROOT)):gate.file_digest(p) for p in sources}
    point_sha=conic.digest_bytes(conic.canonical(trial))
    try:
        methods=full_replay(full,trial)
    except AssertionError as err:
        failure=str(err) or repr(err)
        conic.write_json(out,dict(status="EXACT_ISOTROPIC_ENDPOINT_TRIAL_REJECTED", first_failure=failure,
                point_sha256=point_sha, model_sha256=digest, law=law, forced_bessel=forced,
                source_sha256=pins,accepted_bounds_changed=False))
        print("Isotropic endpoint trial rejected",failure,flush=True)
        return
    dest=model/"isotropicSpread1"
    dest.mkdir()
    counts=dict(variables=len(full["variables"]),equations=len(full["equations"]),cones=len(full["blocks"]))
    result=dict(status="EXACT_FULL_FIXED_H9_ISOTROPIC_ENDPOINT_AND_SPREAD_MARK_FEASIBLE",law=law,
                point_sha256=point_sha, model_sha256=digest, methods=methods,**counts, forced_bessel=forced,
                seed_sha256=rc["point_sha256"],source_sha256=pins,accepted_bounds_changed=False)
    conic.write_json(dest/"original_point.exact.json",trial)
    conic.write_json(dest/"result.json",result)
    conic.write_json(out,dict(result,point_directory=str(dest.relative_to(ROOT))))
    print("Exact isotropic common transverse endpoint repair",counts,flush=True)


if __name__=="__main__":
    main()
