"""Single exact phase-I LP for fixed endpoint data and all original scalar/diagonal rows."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from complete_compact_scalar_fibre_equations import Basis
from check_compact_typed_reciprocal_completion import FULL,PROJ,FIXTURE,RADIUS
from register_compact_edge_dominance import ROOT,inherited_lock,read

SOURCE=ROOT/"results/compact_scalar_fibre_equations_20261226.json"
PHASE="fixed_fibre_diagnostic_slack"


def closure(problem,known,fmpq,prior):
    freq=Counter()
    basis=Basis(known,freq,fmpq)
    rows=[]
    for i,f in enumerate(problem["equations"]):
        raw=basis.raw(f)
        freq.update(raw[1].keys())
        rows.append((len(raw[1]),i,raw))
    for _,i,raw in sorted(rows):
        basis.insert(raw,dict(kind="original_equality",index=i))
    del rows
    nulls=set()
    diagonals=set()
    for _ in prior["zero_diagonal_sweeps"]:
        before=len(basis.rows)
        for bi,block in enumerate(problem["blocks"]):
            M=block["entries"]
            if len(M)==1:continue
            for i,line in enumerate(M):
                if (bi,i) in diagonals:continue
                v,row,ops=basis.eliminate(*basis.raw(line[i]))
                if v or row:continue
                diagonals.add((bi,i))
                for j,f in enumerate(line):
                    key=bi,min(i,j),max(i,j)
                    if not f or key in nulls:continue
                    nulls.add(key)
                    basis.insert(basis.raw(f),dict(kind="psd_zero_diagonal",block_index=bi,
                                      i=i,j=j,zero_diagonal_elimination=ops))
        if len(basis.rows)==before:break
    assert len(basis.rows)==prior["pivots"] and len(nulls)==prior["certified_zero_psd_entries_verified"]
    assert len(diagonals)==prior["certified_zero_diagonals"] and prior["zero_diagonal_fixed_point"]
    return basis,nulls


def from_source(problem,reason):
    if reason["kind"]=="original_equality":return problem["equations"][reason["index"]]
    assert reason["kind"]=="psd_zero_diagonal"
    return problem["blocks"][reason["block_index"]]["entries"][reason["i"]][reason["j"]]


def certified_basis(problem,basis):
    """Replay each normalized pivot from its source before using it in a Farkas expansion."""
    rows=[]
    def apply(f,ops):
        val,row=basis.raw(f)
        for i,c in ops:
            key,b,tail=rows[i]
            assert row.pop(key)==c
            val-=b*c
            for k,v in tail.items():
                x=row.get(k,basis.zero)-c*v
                if x:row[k]=x
                else:row.pop(k,None)
        return val,row
    for idx,(reason,ops,c) in enumerate(basis.proofs):
        if reason["kind"]=="psd_zero_diagonal":
            M=problem["blocks"][reason["block_index"]]["entries"]
            i=reason["i"]
            val,row=apply(M[i][i],reason["zero_diagonal_elimination"])
            assert not val and not row
        val,row=apply(from_source(problem,reason),ops)
        name=basis.rows[idx][0]
        assert row.pop(name)==c
        record=name,val/c,{k:v/c for k,v in row.items()}
        assert record==basis.rows[idx]
        rows.append(record)


def prepare(problem,basis,conic):
    seen=set();sources=[];blocks=[];active=set();counts=Counter()
    def F(v):return Q(str(v))
    for bi,block in enumerate(problem["blocks"]):
        M=block["entries"]
        for j,line in enumerate(M):
            counts["original_diagonals"]+=1
            if len(M)==1:counts["original_scalar_rows"]+=1
            v,row,_=basis.eliminate(*basis.raw(line[j]))
            if not row and v>=0:
                counts["constant_nonnegative"]+=1
                continue
            signature=(v,tuple(sorted(row.items())))
            if signature in seen:
                counts["identical_after_exact_restriction"]+=1
                continue
            seen.add(signature)
            form={k:F(x) for k,x in row.items()}
            if v:form[""]=F(v)
            active.update(row)
            form[PHASE]=Q(1)
            blocks.append(dict(name=f"source_{bi}_{j}",entries=[[form]]))
            sources.append((bi,j))
    assert PHASE not in problem["variables"]
    blocks.append(dict(name="nonnegative_auxiliary",entries=[[{PHASE:Q(1)}]]))
    ordered=[k for k in problem["variables"] if k in active]+[PHASE]
    counts.update(representatives=len(sources),active_full_free_variables=len(active))
    return conic.model(ordered,blocks),sources,dict(counts)


def check_farkas(problem,basis,sources,report,upper):
    F=basis.fmpq
    lam=list(map(F,report["dual"]["scalar_multipliers"]))
    assert min(lam)>=0 and len(lam)==len(sources)+1 and sum(lam)==1
    weights=defaultdict(F)
    source_diag=[]
    for (bi,j),c in zip(sources,lam[:-1],strict=True):
        if not c:continue
        src=problem["blocks"][bi]["entries"][j][j]
        val,row,ops=basis.eliminate(*basis.raw(src))
        for i,k in ops:weights[i]-=c*k
        source_diag.append(dict(block_index=bi,name=problem["blocks"][bi]["name"],diagonal=j,multiplier=str(c)))
    certified_basis(problem,basis)
    equality=[]
    for idx in range(len(basis.rows)-1,-1,-1):
        weight=weights.pop(idx,0)
        if not weight:continue
        reason,ops,c=basis.proofs[idx]
        coeff=weight/c
        for i,k in ops:weights[i]-=coeff*k
        equality.append(dict(source={k:v for k,v in reason.items() if k!="zero_diagonal_elimination"},
                             multiplier=str(coeff),verified_pivot_id=idx))
    assert not any(weights.values())
    val=basis.zero
    final=defaultdict(F)
    def add(f,weight):
        nonlocal val
        constant,row=basis.raw(f)
        val+=weight*constant
        for k,v in row.items():final[k]+=weight*v
    for e in source_diag:
        j=e["diagonal"]
        add(problem["blocks"][e["block_index"]]["entries"][j][j],F(e["multiplier"]))
    for e in equality:add(from_source(problem,e["source"]),F(e["multiplier"]))
    assert not any(final.values()) and val==F(str(upper))<0
    return dict(constant=str(val),original_nonnegative_diagonal_multipliers=source_diag,
                original_equality_and_null_row_multipliers=equality,
                normalized_phase_slack_multiplier=str(lam[-1]),all_pivot_and_null_derivations_replayed=len(basis.rows))


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--name",default="fixedScalarFibre1")
    parser.add_argument("--seconds",type=int,default=360)
    args=parser.parse_args()
    assert args.name.startswith("fixedScalarFibre") and args.name.isalnum() and 0<args.seconds<=750
    from flint import fmpq
    from research.global_formulation import conic,projected_lp_solver as exact,projected_soplex,solver_gate as gate
    out=FULL/args.name
    ready=FULL/"ready1"
    paths=(Path(__file__).resolve(),Path(conic.__file__),Path(exact.__file__),Path(projected_soplex.__file__),
           ROOT/"scripts/complete_compact_scalar_fibre_equations.py",ROOT/"scripts/check_compact_typed_reciprocal_completion.py",
           FIXTURE/"result.json",FIXTURE/"original_point.exact.json",SOURCE,PROJ/"model.json",FULL/"model.json",
           PROJ/"registration/result.json",FULL/"registration/result.json",ready/"solver_ready.json")
    def bindings():
        hashes={str(p.relative_to(ROOT)):gate.file_digest(p) for p in paths}
        for directory in (PROJ,FULL):
            gate.check_registered_input(hashes[str((directory/"model.json").relative_to(ROOT))],directory/"registration/result.json")
        native=gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
        assert native["frozen_input_sha256"]==hashes[str((FULL/"model.json").relative_to(ROOT))]
        return dict(source_sha256=hashes,verified_full_preflight=native)
    before=bindings()
    prior=read(SOURCE);point=read(FIXTURE/"original_point.exact.json");verified=read(FIXTURE/"result.json")
    assert prior["status"]=="EXACT_RADIUS_FREE_AFFINE_COMPLETION" and verified["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE"
    assert prior["projected_point_sha256"]==verified["original_point_sha256"]==before["source_sha256"][str((FIXTURE/"original_point.exact.json").relative_to(ROOT))]
    problem=conic.read_model(FULL/"model.json")
    names=set(problem["variables"])
    known={k:fmpq(v) for k,v in point.items() if k in names and k!=RADIUS}
    assert len(known)==prior["shared_original_coordinates_fixed"]==17334
    basis,nulls=closure(problem,known,fmpq,prior)
    lp,sources,count=prepare(problem,basis,conic)
    objective={PHASE:Q(-1)}
    if not out.exists():out.mkdir()
    desc=out/"source.json"
    fingerprint=dict(**before,counts=count,projected_point_sha256=prior["projected_point_sha256"],
                     phase_model_sha256=conic.digest_bytes(conic.canonical(lp)),auxiliary_objective=objective)
    if desc.exists():
        assert conic.canonical(read(desc))==conic.canonical(fingerprint)
    else:
        conic.write_json(desc,fingerprint)
    work=out/"soplex"
    if not work.exists():
        projected_soplex.solve_lp(lp,objective,seconds=args.seconds,output=work)
    rep=read(work/"result.json")
    cert=exact.verify_solution(lp,objective,rep)
    result=dict(source_manifest_sha256=gate.file_digest(desc),native_report_sha256=gate.file_digest(work/"result.json"),
               objective_exact=cert,original_counts=count,release_radius=True,pivots=len(basis.rows),
               scientific_model_changed=False,full_sdp_feasibility_verified=False,accepted_bounds_changed=False)
    if cert["exact_dual_verified"] and Q(cert["upper_bound"])<0:
        result.update(status="EXACT_FIXED_SCALAR_FIBRE_LINEAR_INFEASIBILITY",
                      original_farkas=check_farkas(problem,basis,sources,rep,Q(cert["upper_bound"])))
    elif cert["exact_primal_verified"] and Q(cert["lower_bound"])==0:
        values=rep["primal"]["values"]
        pt={k:known.get(k,fmpq(values.get(k,"0"))) for k in names}
        if RADIUS not in values and RADIUS not in basis.key_to_id:pt[RADIUS]=fmpq(1581)
        for key,v,row in reversed(basis.rows):
            pt[key]=-v-sum((c*pt[k] for k,c in row.items()),basis.zero)
        def ev(f):
            return basis.rational(f.get("",Q(0)))+sum((basis.rational(v)*pt[k] for k,v in f.items() if k),basis.zero)
        assert all(pt[k]==v for k,v in known.items())
        assert all(ev(f)==0 for f in problem["equations"])
        assert all(ev(problem["blocks"][bi]["entries"][i][j])==0 for bi,i,j in nulls)
        assert all(ev(line[i])>=0 for b in problem["blocks"] for i,line in enumerate(b["entries"]))
        saved=out/"linear_point.exact.json"
        raw={k:str(v) for k,v in pt.items()}
        if not saved.exists():conic.write_json(saved,raw)
        assert read(saved)==raw
        result.update(status="EXACT_FIXED_SCALAR_FIBRE_LINEAR_FEASIBLE",point_sha256=gate.file_digest(saved),
                      resulting_radius=str(pt[RADIUS]),original_equations_checked=len(problem["equations"]),
                      original_zero_psd_entries_checked=len(nulls),original_diagonals_checked=count["original_diagonals"])
    else:
        result["status"]="FIXED_SCALAR_FIBRE_LINEAR_TEST_UNRESOLVED"
    assert bindings()==before
    final=out/"original_check.json"
    if final.exists():assert conic.canonical(read(final))==conic.canonical(result)
    else:conic.write_json(final,result)
    print(result["status"],count,cert,flush=True)


if __name__=="__main__":
    main()
