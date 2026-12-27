"""Compute the complete rational D9 fourth-projection image and try a common tensor repair."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import sys
import json
from flint import fmpq_mat, fmpq

from solve_compact_distance_lp import ROOT,inherited_lock
sys.path.insert(0,str(ROOT))
from research.global_formulation import compact_d9_face_quartics as face,conic,solver_gate as gate

NINE=ROOT/"results/compact_distance_20261223/n9"
BASE=NINE/"quartetBessel1sdp/isotropicFaceAtoms1"
MODEL=NINE/"endpointSupport1sdp"
ENVELOPE=ROOT/"results/compact_axial_fourth_envelope_20261226.json"


def fl(x):return fmpq(str(x))
def py(x):return Q(int(x.numerator),int(x.denominator))
def vector(v):return fmpq_mat([[fl(x)] for x in v])


def observed(point):
    return vector([conic.value(row,point) for row in face.observations(("D9","D9"))])


def replay(X,y,pivot,R):
    yp=fmpq_mat([[y[k,0]] for k in pivot])
    delta=y-R.transpose()*yp
    failed=[j for j in range(delta.nrows()) if delta[j,0]]
    return dict(failed_square_masks=[face.MASKS[j] for j in failed if j<511],
                failed_shell_masks=[face.MASKS[j-511] for j in failed if j>=511],
                failures=len(failed),maximum_absolute_error=max((py(abs(delta[j,0])) for j in failed),default=Q(0)))


def repair_tensor(T,old,trial):
    # Keep all shell contractions and all eighteen physically bounded marginals fixed.
    y0=observed(old);y=observed(trial)
    aim=y-y0
    indices=[j for j in range(511) if (j+1).bit_count() in (1,8)]+list(range(511,1022))
    cut=[fmpq_mat([[T[i,j] for j in indices] for i in range(T.nrows())])]
    piv,_,_=face.reduction(cut[0])
    mandatory=[indices[j] for j in piv]
    obs=face.observations(("D9","D9"))[:511]
    keys=[next(iter(v)) for v in obs]
    prefix="tubemark_D9_D9_m_0_"
    means=[fl(old[prefix+"z0_"+str(k)]) for k in face.MASKS]
    W,u=fl(old[prefix+"W"]),fl(old[prefix+"u"])
    lower=[max(z*z,z*(1-u)-(u+z)*W) for z in means]
    def issue(dT):
        g=T.transpose()*dT
        if any(g[j,0]!=aim[j,0] for j in indices):return None
        bad=[(py(y0[j,0]+g[j,0]-lower[j]),j) for j in range(511) if y0[j,0]+g[j,0]<lower[j]]
        return g,sorted(bad)
    weights_raw=[Q(old[f"flow_D9_square_{i}_{i}"]) for i in range(9)]
    history=[]
    for exponent in (1,0,2):
        # Diagonal metric proposes the repair only. All resulting coefficients and slacks are rational.
        variance=[max(1,round(float(x)*10**6))**exponent for x in weights_raw]
        weight=[]
        for mon in face.QUARTICS:
            c=1
            for j in mon:c*=variance[j]
            weight.append(c)
        active=list(mandatory)
        rhs=[aim[j,0] for j in active]
        for _ in range(21):
            U=fmpq_mat([[T[i,j] for j in active] for i in range(T.nrows())])
            Uweighted=fmpq_mat([[weight[i]*U[i,j] for j in range(U.ncols())] for i in range(U.nrows())])
            G=U.transpose()*Uweighted
            try:
                alpha=G.solve(fmpq_mat([[v] for v in rhs]))
            except (ValueError,ZeroDivisionError):break
            dT=Uweighted*alpha
            result=issue(dT)
            if result is None:break
            g,bad=result
            history.append(dict(exponent=exponent,active_rows=len(active),failed=len(bad),
                                worst_mask=bad[0][1]+1 if bad else None,worst_slack=bad[0][0] if bad else Q(0)))
            if not bad:
                final=dict(trial)
                for j,k in enumerate(keys):final[k]=py(y0[j,0]+g[j,0])
                assert observed(final)==y0+g and face.star_relation(final)==0
                return final,dict(history=history,changed_projection_masks=[i+1 for i,k in enumerate(keys) if final[k]!=trial[k]],
                                  tensor_delta=[py(dT[i,0]) for i in range(dT.nrows())],existence_of_positive_sphere_measure_verified=False)
            _,index=bad[0]
            if index in active:break
            active.append(index);rhs.append(lower[index]-y0[index,0])
    return None,dict(history=history)


def main():
    inherited_lock();sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__);parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--tensor-repair",action="store_true");a=parser.parse_args()
    out=(ROOT/a.out).resolve();assert __debug__ and out.is_relative_to(ROOT/"results") and not out.exists()
    from check_compact_interval_endpoint_primal import candidate
    prior=json.loads((BASE/"result.json").read_bytes());raw=json.loads((BASE/"original_point.exact.json").read_bytes())
    assert prior["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    old={k:Q(v) for k,v in raw.items()}
    trial,law=candidate(old,json.loads(ENVELOPE.read_bytes()))
    T=face.tensor_maps();pivot,R,rank=face.reduction(T)
    assert T.nrows()==495 and T.ncols()==1022
    eq=face.identities(pivot,R,set(trial))
    before=replay(T,observed(old),pivot,R);after=replay(T,observed(trial),pivot,R)
    assert not before["failures"] and face.star_relation(old)==0
    assert after["failures"]>0 and face.star_relation(trial)!=0
    assert law["changed_projection_masks"]==[k for k in (509,447) if old[f"tubemark_D9_D9_m_z0_{k}_z0_{k}"]!=trial[f"tubemark_D9_D9_m_z0_{k}_z0_{k}"]]
    print("Rank square / with shell",rank,len(pivot),"failed interval repair",after["failures"],flush=True)
    controls={}
    if a.tensor_repair:
        final,controls=repair_tensor(T,old,trial)
        if final is not None:
            assert replay(T,observed(final),pivot,R)["failures"]==0
            from register_compact_mixed_singleton_owners import full_replay
            model=conic.read_model(MODEL/"model.json")
            try:
                methods=full_replay(model,final)
            except AssertionError as err:
                controls["failure_on_original_parent"]=str(err)
            else:
                controls.update(exact_parent_replay=methods,full_point_sha256=conic.digest_bytes(conic.canonical(final)))
                dest=out.with_name(out.stem+"_point.json")
                assert not dest.exists()
                conic.write_json(dest,final);controls["full_point_path"]=str(dest.relative_to(ROOT))
    dep={}
    for j in range(R.ncols()):
        if j in pivot:continue
        dep[j]={k:py(R[i,j]) for i,k in enumerate(pivot) if R[i,j]}
    sources=[Path(__file__),Path(face.__file__),ROOT/face.NOTE,BASE/"original_point.exact.json",BASE/"result.json",ENVELOPE,
             ROOT/"scripts/check_compact_interval_endpoint_primal.py",ROOT/"research/global_formulation/compact_diameter_transverse_mark.py"]
    if a.tensor_repair:sources.extend((MODEL/"model.json",ROOT/"scripts/register_compact_mixed_singleton_owners.py"))
    conic.write_json(out,dict(status="EXACT_COMPLETE_D9_FACE_QUARTIC_LINEAR_IMAGE",quartic_monomials=495,nonempty_masks=511,
        squared_projection_rank=rank,augmented_rank=len(pivot),rank_verification="Original map equals pivot-column matrix times its RREF coefficient matrix",
        independent_indices=pivot,dependent_column_formulas=dep,emitted_scientific_equalities=len(eq),
        common_52_atom_point=before,completed_interval_trial=after,six_term_identity_slack=face.star_relation(trial),
        old_point_sha256=prior["point_sha256"],interval_trial_sha256=conic.digest_bytes(conic.canonical(trial)),tensor_repair=controls,
        source_sha256={str(f.resolve().relative_to(ROOT)):gate.file_digest(f) for f in sources},accepted_bounds_changed=False))


if __name__=="__main__":main()
