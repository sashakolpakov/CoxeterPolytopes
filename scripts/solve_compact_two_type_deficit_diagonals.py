"""Price the global deficit using every original and prepared diagonal of twoTypeOpening1sdp."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import gc
import os
import sys

from register_compact_edge_dominance import ROOT,inherited_lock,read


NINE=ROOT/"results/compact_distance_20261223/n9"
TWO=NINE/"twoTypeOpening1sdp"
BOX=NINE/"conditionalBox1sdp"
BOX_PRICE=ROOT/"results/compact_conditional_edge_pair_intervals_20261226.json"
GRAM_PRICE=ROOT/"results/compact_strict_scalar_gram_20261226.json"
PREVIOUS_NUMERIC=BOX/"coneDistanceCheck1/result.json"
JUNG=Q(10000,1212201)
NOTE=ROOT/"research/global_formulation/compact_two_type_deficit_diagonals.md"


def direction_forms(model,conic):
    named={b["name"]:b["entries"] for b in model["blocks"]}
    forms={}
    counts=Counter()
    def add(family,tag,name,q,expected=None):
        M=named[name]
        assert q and all(0<=idx<len(M) for idx in q)
        row=conic.plus(*(conic.times(a*b,M[i][j]) for i,a in q.items() for j,b in q.items()))
        if expected is not None and row!={k:Q(v) for k,v in expected.items() if Q(v)}:
            return False
        forms[tag]=(row,dict(block=name,direction=q,receipt_family=family))
        counts[family]+=1
        return True
    box=read(BOX_PRICE)
    assert box["status"]=="EXACT_CONDITIONAL_EDGE_INTERVAL_VIOLATIONS"
    for rec in box["rational_violations"]:
        name="conditional_box_"+rec["test"]
        q={i:Q(v) for i,v in enumerate(rec["direction"]) if Q(v)}
        assert add("registered_box_directions",name,name,q,rec["necessary_row"])
    assert counts["registered_box_directions"]==85
    old=read(GRAM_PRICE)
    for j,rec in enumerate(old["cuts"]):
        idx=rec["block_index"]
        q={int(i):Q(v) for i,v in rec["direction"].items() if Q(v)}
        full=f"full_scalar_projection_block_{idx}"
        options=[(full,q)]
        ii=sorted(q)
        if len(ii)==2:
            part=f"full_scalar_projection_pair_{idx}_{ii[0]}_{ii[1]}"
            options.append((part,dict(enumerate(q[k] for k in ii))))
        for name,d in options:
            if name in named and add("archived_gram_directions",f"older_gram_{j}",name,d,rec["row"]):
                break
        else:
            counts["archived_directions_without_literal_block_match"]+=1
    native=read(PREVIOUS_NUMERIC)
    assert native["verified_preflight"]["frozen_input_sha256"]==read(BOX/"result.json")["model_sha256"]
    for j,rec in enumerate(native["original_cone_witnesses"]):
        q={int(i):Q(v) for i,v in rec["direction"].items() if Q(v)}
        assert len(named[rec["name"]])==rec["order"] and add(
            "archived_box_native_directions",f"box_native_{j}",rec["name"],q)
    return forms,dict(counts)


def build_registry(original,prepared,maps,measured,conic):
    @lru_cache(maxsize=32768)
    def project_tuple(pairs):
        return conic.plus(*({ "":v} if not k else conic.times(v,maps[k]) for k,v in pairs))
    def project(row):
        return project_tuple(tuple(sorted(row.items())))
    assert all(not project(row) for row in original["equations"])
    rows=[]
    origins=[]
    seen={}
    counts=Counter()
    for kind,model in (("original",original),("prepared",prepared)):
        for bi,b in enumerate(model["blocks"]):
            for i,line in enumerate(b["entries"]):
                f=project(line[i]) if kind=="original" else line[i]
                add_row(f,(kind,bi,i),rows,origins,seen,counts)
    for tag,(row,_) in measured.items():
        add_row(project(row),("direction",tag),rows,origins,seen,counts)
    assert not prepared["equations"]
    return rows,origins,dict(counts),project


def add_row(row,source,rows,origins,seen,counts):
    kind=source[0]
    counts[kind+"_all"]+=1
    if not any(row):
        if row.get("",Q(0))>=0:
            counts[kind+"_constant_nonnegative"]+=1
            return
    pairs=tuple(sorted(row.items()))
    scale=abs(next((c for k,c in pairs if k),row.get("",Q(1))))
    assert scale>0
    key=tuple((k,c/scale) for k,c in pairs)
    if key in seen:
        counts[kind+"_duplicate_positive_ray"]+=1
        return
    seen[key]=len(rows)
    rows.append(dict(name="diag_price_"+str(len(rows)),entries=[[row]]))
    origins.append(source)
    counts[kind+"_kept"]+=1


def prepared_source(source,original,prepared,measured,project):
    kind=source[0]
    if kind=="direction":
        tag=source[1]
        return project(measured[tag][0]),dict(kind=kind,tag=tag,**measured[tag][1])
    _,bi,i=source
    b=(original if kind=="original" else prepared)["blocks"][bi]
    form=b["entries"][i][i]
    return (project(form) if kind=="original" else form),dict(kind=kind,block=b["name"],index=bi,diagonal=i)


def write_checked(path,data,conic):
    if path.exists():
        assert conic.canonical(read(path))==conic.canonical(data)
    else:
        conic.write_json(path,data)


def evaluate_all(original,prepared,measured,maps,free,obj0,obj,section,conic):
    from flint import fmpq
    raw={k:conic.value(f,free) for k,f in maps.items()}
    assert raw["N_D9"]+raw["N_E8"]==1 and raw["N_E8"]==raw["N_A1"]
    assert (section=="global" or (section=="E8" and raw["N_D9"]==0) or (section=="D9" and raw["N_E8"]==0))
    def evaluator(values):
        data={k:fmpq(v.numerator,v.denominator) for k,v in values.items()}
        data[""]=fmpq(1)
        def ev(f):
            return sum((data[k] if v==1 else -data[k] if v==-1 else fmpq(v.numerator,v.denominator)*data[k]
                        for k,v in f.items()),fmpq(0))
        return ev
    result={}
    for tag,model,point in (("original",original,raw),("prepared",prepared,free)):
        ev=evaluator(point)
        assert all(ev(eq)==0 for eq in model["equations"])
        count=0
        for b in model["blocks"]:
            for i,line in enumerate(b["entries"]):
                assert ev(line[i])>=0,(tag,b["name"],i)
                count+=1
        result[tag+"_diagonals"]=count
        result[tag+"_equations"]=len(model["equations"])
        if tag=="original":
            assert all(ev(f)>=0 for f,_ in measured.values())
    D=conic.value(obj0,raw)
    assert D==1-raw["E_A1"]-raw["E_E8"]-raw["E_D9"]==conic.value(obj,free)
    return raw,dict(**result,direction_checks=len(measured),deficit=D,endpoint_masses={k:raw[k] for k in ("N_D9","N_E8")})


def solve_section(section,original,prepared,measured,maps,rows,origins,project,obj0,obj,seconds,out,conic,exact,backend,gate):
    tmp=out/section
    tmp.mkdir(exist_ok=True)
    type_key={"E8":"N_D9","D9":"N_E8"}.get(section)
    equations=[project({type_key:Q(1)})] if type_key else []
    lp=conic.model(prepared["variables"],rows,equations)
    solve=tmp/"soplex"
    if not solve.exists():
        backend.solve_lp(lp,obj,seconds=seconds,output=solve)
    rep=read(solve/"result.json")
    audit=exact.verify_solution(lp,obj,rep)
    result=dict(audit=audit,native_artifact_sha256=gate.file_digest(solve/"result.json"),
                extra_original_type_mass_equality=type_key,full_sdp_primal_verified=False)
    if audit["exact_dual_verified"]:
        lam=list(map(Q,rep["dual"]["scalar_multipliers"]))
        eta=list(map(Q,rep["dual"]["equality_multipliers"]))
        assert len(lam)==len(origins) and len(eta)==len(equations)
        combo=[obj]
        dual_rows=[]
        for idx,weight in enumerate(lam):
            if weight:
                assert weight>0
                row,src=prepared_source(origins[idx],original,prepared,measured,project)
                assert row==rows[idx]["entries"][0][0]
                combo.append(conic.times(weight,row))
                dual_rows.append(dict(source=src,multiplier=weight))
        combo.extend(conic.times(c,e) for c,e in zip(eta,equations))
        upper=Q(audit["upper_bound"])
        assert conic.plus(*combo)==({"":upper} if upper else {})
        result.update(upper_bound=upper,dual_original_or_prepared_sources=dual_rows,pure_equality_multipliers=eta,
                      prepared_stationarity_exact=True)
    if audit["exact_primal_verified"]:
        free={k:Q(v) for k,v in rep["primal"]["values"].items()}
        raw,checks=evaluate_all(original,prepared,measured,maps,free,obj0,obj,section,conic)
        assert checks["deficit"]==Q(audit["lower_bound"])<=JUNG
        point=tmp/"original_linear_point.exact.json"
        write_checked(point,raw,conic)
        assert raw=={k:Q(v) for k,v in read(point).items()}
        result.update(original_primal_replay=checks,original_primal_sha256=gate.file_digest(point),
                      diagonal_LP_lower_bound=checks["deficit"])
    result["status"]="EXACT_DIAGONAL_LP_OPTIMUM" if audit["exact_optimum_verified"] else "DIAGONAL_LP_INCOMPLETE"
    write_checked(tmp/"original_check.json",result,conic)
    print(section,result["status"],audit,flush=True)
    return result


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--model",default="twoTypeOpening1sdp",choices=("twoTypeOpening1sdp","axisBudget1sdp"))
    parser.add_argument("--output",default="globalDeficitDiagonals1")
    parser.add_argument("--sections",default="global",help="Comma-separated global,E8,D9")
    parser.add_argument("--seconds",type=int,default=110)
    args=parser.parse_args()
    sections=args.sections.split(",")
    assert len(set(sections))==len(sections) and set(sections)<={"global","E8","D9"}
    assert args.output.isalnum() and 5<=args.seconds<=300
    base=NINE/args.model
    ready=base/"ready1"
    from research.global_formulation import conic,solver_gate as gate,projected_lp_solver as exact,projected_soplex as backend
    preflight=gate.verify_native(ready/"input.dat-s",ready/"solver_ready.json")
    reg=read(base/"result.json")
    assert reg["model_sha256"]==preflight["frozen_input_sha256"]==gate.file_digest(base/"model.json")
    gate.check_registered_input(reg["model_sha256"],base/"registration/result.json")
    parent=BOX if base==TWO else TWO
    assert read(base/"registration/result.json")["parent_input_sha256"]==gate.file_digest(parent/"model.json")
    assert read(TWO/"result.json")["parent_sha256"]==gate.file_digest(BOX/"model.json")
    assert read(base/"objective.json")=={}
    sources=[Path(__file__).resolve(),NOTE,base/"registration/result.json",base/"result.json",base/"model.json",
             base/"objective.json",ready/"solver_ready.json",ready/"equilibrated.exact.json",
             ready/"equilibrated_substitutions.exact.json",parent/"model.json",TWO/"result.json",BOX/"result.json",BOX_PRICE,GRAM_PRICE,PREVIOUS_NUMERIC,
             Path(exact.__file__).resolve(),Path(backend.__file__).resolve(),Path(gate.__file__).resolve(),Path(conic.__file__).resolve()]
    def pins():
        return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in sources}
    bound=pins()
    original=conic.read_model(base/"model.json")
    prepared=conic.read_model(ready/"equilibrated.exact.json")
    maps={k:{j:Q(c) for j,c in f.items()} for k,f in read(ready/"equilibrated_substitutions.exact.json").items()}
    assert set(maps)==set(original["variables"]) and len(original["blocks"])==reg["cones"]
    free=set(prepared["variables"])
    assert all(set(f)-{""}<=free for f in maps.values())
    measured,control=direction_forms(original,conic)
    rows,origins,counts,project=build_registry(original,prepared,maps,measured,conic)
    obj0={"":Q(1),**{k:Q(-1) for k in original["variables"] if k.startswith("E_")}}
    obj=project(obj0)
    jung=next(b["entries"][0][0] for b in original["blocks"] if b["name"]=="all_center_nine_contact_diameter_gap")
    assert project(jung)==conic.plus({"":Q(10000)},conic.times(-1212201,obj))
    out=base/args.output
    out.mkdir(exist_ok=True)
    manifest=dict(status="VERIFIED_TWO_TYPE_DEFICIT_DIAGONAL_RELAXATION",source_sha256=bound,
                  verified_preflight=preflight,original_objective=obj0,projected_objective=obj,
                  original_sdp_objective_unchanged=True,native_upper_source="all_center_nine_contact_diameter_gap",
                  inherited_global_upper=JUNG,row_inventory=counts,direct_direction_inventory=control,
                  prepared_variables=len(free),unique_scalar_rows=len(rows),scientific_model_changed=False)
    write_checked(out/"source.json",manifest,conic)
    gc.collect()
    results={}
    for s in sections:
        results[s]=solve_section(s,original,prepared,measured,maps,rows,origins,project,obj0,obj,args.seconds,out,conic,exact,backend,gate)
        gc.collect()
    assert pins()==bound
    receipt=out/("summary_"+"_".join(sections)+".json")
    write_checked(receipt,dict(source_manifest_sha256=gate.file_digest(out/"source.json"),
       sections={k:{x:v for x,v in r.items() if x in ("status","upper_bound","diagonal_LP_lower_bound","original_primal_sha256")}
                 for k,r in results.items()},accepted_bounds_changed=False),conic)


if __name__=="__main__":
    main()
