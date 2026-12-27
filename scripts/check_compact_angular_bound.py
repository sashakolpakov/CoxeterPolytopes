"""Short integer proof of the vanishing of the compact angular objective.

Search for a short expression only by rounding and deleting terms in an
already verified solution. Replay the final proof using plain rational sums
on the registered scientific LP. No numerical optimizer is called here.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import sys,os,json,re

ROOT=Path(__file__).resolve().parents[1]


def units(P):
    explicit=set()
    for b in P["blocks"]:
        assert len(b["entries"])==len(b["entries"][0])==1
        row=b["entries"][0][0]
        if len(row)==1:
            name,value=next(iter(row.items()))
            if name and value==1:
                explicit.add(name)
    assert explicit==set(P["variables"])
    return explicit


def evaluate(P,rules):
    names=units(P)
    total=dict.fromkeys(names,Q(0))
    labels=P["metadata"]["equality_labels"]
    assert len(labels)==len(P["equations"])
    for kind,rows in (("eq",P["equations"]),("ge",P["blocks"])):
        idx=set()
        for i,n in rules[kind]:
            assert type(i)==int and type(n)==int and 0<=i<len(rows) and i not in idx
            idx.add(i)
            assert n if kind=="eq" else n>0
            row=rows[i] if kind=="eq" else rows[i]["entries"][0][0]
            for k,x in row.items():
                assert k in names and type(x) in (int,Q)
                total[k]+=n*x
    return total


def smaller(P,r):
    def values(k):
        return list(map(Q,r["dual"][k]))
    multi=values("scalar_multipliers")
    dual=values("equality_multipliers")
    assert min(multi)>=0
    atoms=[]
    for i,(b,x) in enumerate(zip(P["blocks"],multi,strict=True)):
        if not x:
            continue
        row=b["entries"][0][0]
        if len(row)==1 and next(iter(row.values()))>0:
            continue
        assert "" not in row
        atoms.append(("ge",i,x,row))
    for i,(row,x) in enumerate(zip(P["equations"],dual,strict=True)):
        if x:
            assert "" not in row
            atoms.append(("eq",i,x,row))
    records=[]
    for scale in (1,2,4,8,16,32,64,128,256,512,1024,4096,32768,2**20,2**30,2**40):
        rules={"eq":[],"ge":[]}
        for kind,i,x,row in atoms:
            if n:=round(x*scale):
                rules[kind].append([i,n])
        total=evaluate(P,rules)
        errors=sum(x>0 for x in total.values())+int(total["slack"]>=0)
        records.append((scale,errors))
        if not errors:
            break
    else:
        raise ArithmeticError(records)
    order=[(sum((abs(n*c) for c in row.values()),Q(0)),kind,i,n,row)
           for kind,i,x,row in atoms if (n:=round(x*scale))]
    chosen={(k,i):n for h,k,i,n,row in order}
    for seq in (sorted(order),sorted(order,reverse=True)):
        for _,k,i,n,row in seq:
            if (k,i) not in chosen:
                continue
            if all((total[s]-n*x<0 if s=="slack" else total[s]-n*x<=0)
                      for s,x in row.items()):
                del chosen[k,i]
                for s,x in row.items():
                    total[s]-=n*x
    rules={kind:[[i,n] for (k,i),n in sorted(chosen.items()) if kind==k] for kind in ("eq","ge")}
    return rules,records,len(order)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use monitored execution")
    p=ArgumentParser()
    p.add_argument("--model",type=Path,required=True)
    p.add_argument("--certificate",default="dense2")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--replay",type=Path)
    a=p.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,projected_lp_solver as solver
    F=(ROOT/a.model).resolve()
    out=(ROOT/a.output).resolve()
    assert all(k.is_relative_to(ROOT/"results") for k in (F,out)) and not out.exists()
    def read(f):
        return json.loads((ROOT/f).read_bytes())
    original=F/"model.json"
    digest=gate.file_digest(original)
    status=gate.check_registered_input(digest,F/"registration/result.json")
    assert status["kind"]=="checked_constraint_extension"
    source=[__file__,conic.__file__,gate.__file__,solver.__file__,original,F/"objective.json",
            F/"registration/result.json",*status["bound_artifacts"]]
    source.append(a.replay if a.replay else F/a.certificate/"exact.json")
    def bind():
        return {str((ROOT/k).relative_to(ROOT)):gate.file_digest(ROOT/k) for k in source}
    before=bind()
    P=conic.read_model(original)
    assert P["metadata"]["regime"]=="angle" and P["metadata"]["objective_coordinate"]=="slack"
    obj={k:Q(v) for k,v in read(F/"objective.json").items()}
    assert obj=={"slack":1}
    if a.replay:
        f=read(a.replay)
        assert f["source_model_sha256"]==digest
        proof=f["proof"]
        extra={}
    else:
        r=read(F/a.certificate/"exact.json")
        review=solver.verify_solution(P,obj,r)
        assert review["exact_optimum_verified"] and review["upper_bound"]=="0"
        proof,log,prev=smaller(P,r)
        extra=dict(prior_check=review,grid_attempts=log,initial_terms=prev)
    z=evaluate(P,proof)
    assert max(z.values())<=0 and z["slack"]<0
    stats=Counter(re.sub(r"_\d.*$","",P["blocks"][i]["name"]) for i,n in proof["ge"])
    result=dict(source_model_sha256=digest,source_bindings=before,
        threshold=P["metadata"]["threshold"],simply_laced=P["metadata"]["simply_laced_meeting_pairs"],
        verified_nonpositive_columns=len(z),negative_columns=sum(x<0 for x in z.values()),
        slack_coefficient=z["slack"],families=dict(stats),used_inequalities=len(proof["ge"]),
        used_equations=len(proof["eq"]),proof=proof,accepted_bounds_changed=False,
        geometric_review="pending",status="STRICT_SLACK_COEFFICIENT_VERIFIED",**extra)
    assert bind()==before
    conic.write_json(out,result)
    assert evaluate(P,read(out)["proof"])==z
    print({k:v for k,v in result.items() if k not in ("proof","source_bindings","families")},flush=True)


if __name__=="__main__":
    main()
