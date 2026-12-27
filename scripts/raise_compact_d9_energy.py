"""Search for an original H9 primal by deforming its single D9 height Gram."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import os
from pathlib import Path
import sys

from extract_compact_nine_pure import RADIUS, branch_rows, read
from solve_compact_distance_lp import ROOT, inherited_lock


def directions(H, h, gram):
    """Candidate directions for the 45 independent second moments."""
    n = len(h)
    pairs = list(combinations_with_replacement(range(n),2))
    def outer(u):
        return [[a*b for b in u] for a in u]
    hh = outer(h)
    yield "scale_second_moments", H
    yield "square_of_mean", hh
    yield "add_covariance", [[H[i][j]-hh[i][j] for j in range(n)] for i in range(n)]
    yield "remote_gram", gram
    yield "unit_diagonal", [[Q(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        yield f"donor_column_{i}",outer(H[i])
    for i,j in pairs:
        yield f"entry_{i}_{j}",[[Q(int((min(a,b),max(a,b))==(i,j))) for a in range(n)] for b in range(n)]


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the one-thread scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"] = inherited_lock()
    p = ArgumentParser(description=__doc__)
    for name in ("model","point","output"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--deficit",type=Q,default=Q(1,10**8))
    args=p.parse_args()
    model,path,out=((ROOT/v).resolve() for v in (args.model,args.point,args.output))
    assert model.parent==ROOT/"results/compact_distance_20261223/n9"
    assert path.is_relative_to(model) and out.parent==model and not out.exists()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic, solver_gate as gate, compact_nine_traces as traces
    from research.global_formulation.compact_diameter_pair import metric
    ready=model/"ready"
    files=[Path(__file__),ROOT/"scripts/extract_compact_nine_pure.py",Path(conic.__file__),Path(gate.__file__),
           Path(traces.__file__),ROOT/"research/global_formulation/compact_diameter_pair.py",
           model/"model.json",model/"registration/result.json",path,path.parent/"result.json",
           ready/"result.json",ready/"solver_ready.json",ready/"equilibrated.exact.json",
           ready/"equilibrated_substitutions.exact.json"]
    def pins():
        return {str(f.relative_to(ROOT)):gate.file_digest(f) for f in files}
    before=pins()
    sha=before[str((model/"model.json").relative_to(ROOT))]
    gate.check_registered_input(sha,model/"registration/result.json")
    assert gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")["frozen_input_sha256"]==sha
    rec=read(ready/"result.json")
    reduced=conic.read_model(ready/"equilibrated.exact.json")
    subs={k:{j:Q(v) for j,v in form.items()} for k,form in read(ready/"equilibrated_substitutions.exact.json").items()}
    assert conic.digest_bytes(conic.canonical(reduced))==rec["prepared_matrix_sha256"]
    assert conic.digest_bytes(conic.canonical(subs))==rec["prepared_substitutions_sha256"]
    old={k:Q(v) for k,v in read(path).items()}
    donor=read(path.parent/"result.json")
    assert donor["status"]=="EXACT_PURE_D9_ORIGINAL_SDP_FEASIBLE"
    assert donor["source_bindings"][str((model/"model.json").relative_to(ROOT))]==sha
    assert conic.digest_bytes(conic.canonical(old))==donor["point_sha256"]
    assert old["flow_D9_mass"]==1 and old["flow_E8_1_mass"]==0
    assert all(set(subs[k])=={k} for k in reduced["variables"])
    free={k:old[k]/subs[k][k] for k in reduced["variables"]}
    assert {k:conic.value(v,free) for k,v in subs.items()}==old
    pairs=list(combinations_with_replacement(range(9),2))
    names={(i,j):f"flow_D9_square_{i}_{j}" for i,j in pairs}
    cols=[names[pair] for pair in pairs]
    active=set(cols)|{RADIUS}
    assert all(k in free and subs[k]=={k:Q(1)} for k in active)
    C=traces.trace_forms()[2]["D9"]
    costs=[C[i][j]*(1 if i==j else 2) for i,j in pairs]
    E=old["E_D9"]
    target=1-args.deficit
    assert 0<E<target<1 and E==sum(free[k]*c for k,c in zip(cols,costs))
    h=[old[f"flow_D9_height_{i}"] for i in range(9)]
    H=[[old[names[min(i,j),max(i,j)]] for j in range(9)] for i in range(9)]
    # Raise the strict-radius witness to leave a positive determinant at target.
    # This is a proposal only; all scientific rows mentioning it are checked.
    seed=dict(free)
    seed[RADIUS]=max(seed[RADIUS],2/args.deficit)
    blocks=[b for b in reduced["blocks"] if any(active.intersection(row) for arr in b["entries"] for row in arr)]
    assert not reduced["equations"]
    def inspect(point):
        if sum(point[k]*c for k,c in zip(cols,costs))!=target:
            raise ValueError("Changed target energy")
        for block in blocks:
            entries=block["entries"]
            if len(entries)==1:
                if conic.value(entries[0][0],point)<0:
                    return block["name"]
            else:
                try:
                    conic.psd_pivots([[conic.value(a,point) for a in row] for row in entries])
                except ValueError:
                    return block["name"]
        return None
    out.mkdir()
    result=dict(status="NO_VERIFIED_ENERGY_DEFORMATION",source_bindings=before,
                donor_sha256=donor["point_sha256"],source_energy=E,target_energy=target,
                variable_second_moments=len(cols),affected_reduced_blocks=len(blocks),
                accepted_bounds_changed=False)
    attempted=Counter()
    def accept(point,description):
        failure=inspect(point)
        if failure:
            attempted[failure]+=1
            return False
        lifted={k:conic.value(v,point) for k,v in subs.items()}
        assert lifted["E_D9"]==target
        assert all(conic.value(row,lifted)==0 for row in branch_rows("D9").values())
        original=conic.read_model(model/"model.json")
        check=conic.check_point(original,lifted)
        conic.write_json(out/"original_point.exact.json",lifted)
        restored={k:Q(v) for k,v in read(out/"original_point.exact.json").items()}
        replay=conic.check_point(original,restored)
        assert replay==check
        conic.write_json(out/"original_check.json",replay)
        result.update(status="EXACT_PURE_D9_ORIGINAL_SDP_FEASIBLE",proposal=description,
                      energy=target,point_sha256=replay["candidate_sha256"],
                      original_equations=replay["equalities_checked"],original_cones=len(replay["blocks"]))
        return True
    for label,D in directions(H,h,metric("D9")):
        direction=[D[i][j] for i,j in pairs]
        trace=sum(c*d for c,d in zip(costs,direction))
        if trace<=0:
            continue
        trial=dict(seed)
        for k,d in zip(cols,direction):
            trial[k]+=(target-E)*d/trace
        if accept(trial,label):
            break
    result["rejected_proposals_by_first_block"]=dict(attempted)
    assert pins()==before
    conic.write_json(out/"result.json",result)
    print(result["status"],"target",target,"rejections",sum(attempted.values()),flush=True)


if __name__=="__main__":
    main()
