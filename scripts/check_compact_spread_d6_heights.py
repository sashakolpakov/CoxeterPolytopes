"""Test rational deformations of all six D6 marked heights against a frozen fixed-nine child."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from register_compact_prism_marked_products import CHILD, ROOT, full_replay, inherited_lock, read


def change_core(point, amplitude):
    from flint import fmpq_mat
    from research.global_formulation.compact_transverse_neighbour_cut import BONDS

    prefix = "tubemark_D9_D9_m_"
    r = point["diameter_D9_D9_0_1"]
    assert point["diameter_D9_D9_0_0"]==1 and r>0
    gram = fmpq_mat([[str(Q(i==j)-Q(int(tuple(sorted((i,j))) in BONDS),2)) for j in range(6)]
                     for i in range(6)])
    inverse = gram.inv()
    def dual(h):
        return [sum(Q(str(inverse[i,j]))*h[j] for j in range(6)) for i in range(6)]
    def dot(h,k):
        return sum(x*y for x,y in zip(h,k,strict=True))
    old = [point[prefix+"0_l"+str(i)] for i in range(6)]
    x = dual(old)
    assert x == [point[prefix+"0_x"+str(i)] for i in range(6)] and min(old)>0
    assert len({old[i] for i in (0,1,2,4,5)})==1
    delta = [r*amplitude*i for i in (1,2,3,0,4,5)]
    delta[3] = -dot(x,delta)/x[3]
    assert dot(x,delta)==0
    energy = dot(x,old)
    curvature = dot(delta,dual(delta))/energy
    new = [((1-curvature)*h+2*d)/(1+curvature) for h,d in zip(old,delta,strict=True)]
    y = dual(new)
    assert dot(new,y)==energy and min(new)>0 and len(set(new))==6
    old_means = {side+str(i):values[i] for side,values in (("l",old),("m",old),("x",x),("y",x)) for i in range(6)}
    new_means = {side+str(i):values[i] for side,values in (("l",new),("m",new),("x",y),("y",y)) for i in range(6)}
    out = dict(point)
    for name, value in point.items():
        if name.startswith(prefix):
            scale = Q(1)
            for token in name[len(prefix):].split("_"):
                if token in old_means:
                    scale *= new_means[token]/old_means[token]
            out[name] = value*scale
    for i in range(6):
        assert out[prefix+"l"+str(i)+"_l"+str(i)]==new[i]**2
    return out, dict(tangent_amplitude=amplitude, direct_unscaled_heights=[z/r for z in new],
                     original_heights=[z/r for z in old], preserved_core_energy=energy,
                     changed_existing_coordinates=sum(out[k]!=v for k,v in point.items()))


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic, solver_gate as gate

    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--model",type=Path,default=CHILD)
    parser.add_argument("--seed",type=Path,default=CHILD/"reducedTime1")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    model_dir, seed, out=[(ROOT/p).resolve() for p in (args.model,args.seed,args.out)]
    assert out.parent==ROOT/"results" and not out.exists()
    assert all(p.is_relative_to(ROOT/"results") for p in (model_dir,seed))
    digest=gate.file_digest(model_dir/"model.json")
    gate.check_registered_input(digest,model_dir/"registration/result.json")
    receipt,raw=read(seed/"result.json"),read(seed/"original_point.exact.json")
    assert conic.digest_bytes(conic.canonical(raw))==receipt["point_sha256"]
    model=conic.read_model(model_dir/"model.json")
    original={k:Q(v) for k,v in raw.items()}
    assert original.keys()==set(model["variables"])
    trials=[]
    accepted=None
    for amplitude in (Q(1), Q(2), Q(1,2), Q(1,4), Q(1,8), Q(1,16)):
        point,law=change_core(original,amplitude)
        try:
            methods=full_replay(model,point)
        except AssertionError as error:
            trials.append(dict(law=law,first_failure=str(error)))
            continue
        directory=model_dir/"spreadD6Heights1"
        directory.mkdir()
        conic.write_json(directory/"original_point.exact.json",point)
        point_sha=conic.digest_bytes(conic.canonical(point))
        conic.write_json(directory/"result.json",dict(status="EXACT_FIXED_H9_SPREAD_D6_MARKED_HEIGHTS_FEASIBLE",
            law=law,model_sha256=digest,point_sha256=point_sha,methods=methods,variables=len(model["variables"]),
            equations=len(model["equations"]),cones=len(model["blocks"]),seed_sha256=receipt["point_sha256"],
            accepted_bounds_changed=False))
        trials.append(dict(law=law,first_failure=None,point_sha256=point_sha))
        accepted=str(directory.relative_to(ROOT))
        break
    sources=[Path(__file__).resolve(),ROOT/"scripts/register_compact_mixed_singleton_owners.py",
             ROOT/"scripts/verify_compact_endpoint_primal_and_price.py",
             ROOT/"research/global_formulation/compact_transverse_neighbour_cut.py",
             model_dir/"model.json",model_dir/"registration/result.json",seed/"original_point.exact.json",seed/"result.json"]
    conic.write_json(out,dict(status="EXACT_SPREAD_D6_HEIGHT_TRIALS_COMPLETE",trials=trials,
        parent_model_sha256=digest,exact_feasible_point=accepted,
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in sources},accepted_bounds_changed=False))
    print("Spread D6 heights, exact feasible point",accepted,flush=True)


if __name__=="__main__":
    main()
