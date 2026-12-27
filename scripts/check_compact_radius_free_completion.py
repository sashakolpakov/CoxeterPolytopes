"""Bounded exact equality and PSD-null propagation for a single original-coordinate fibre."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import os
import sys

from check_compact_typed_reciprocal_completion import FULL,PROJ,FIXTURE,RADIUS
from register_compact_edge_dominance import ROOT, inherited_lock, read


class Obstruction(Exception):
    def __init__(self,record,dependencies):
        self.record=record
        self.dependencies=dependencies


class Reduction:
    def __init__(self,known,width,steps,pivots):
        self.known=known
        self.width=width
        self.steps=steps
        self.max_pivots=pivots
        self.table={}
        self.proofs={}
        self.stats=Counter()

    def reduce(self,form):
        """Eliminate frozen scalars and certified pivots, reporting the exact dependencies."""
        value=Q(0)
        row={}
        for k,c in form.items():
            if not k:
                value+=c
            elif k in self.known:
                value+=c*self.known[k]
            elif c:
                row[k]=c
        used=[]
        while row and len(row)<=self.width and len(used)<self.steps:
            key=max((k for k in row if k in self.table),default=None)
            if key is None:
                break
            multiplier=row.pop(key)
            constant,tail=self.table[key]
            value-=multiplier*constant
            for k,c in tail.items():
                new=row.get(k,0)-multiplier*c
                if new:row[k]=new
                else:row.pop(k,None)
            used.append((key,multiplier))
        return value,row,used

    def equation(self,form,source,dependencies=()):
        value,row,used=self.reduce(form)
        all_deps=tuple(dict.fromkeys([*dependencies,*(k for k,c in used)]))
        if not row:
            if value:
                raise Obstruction(dict(kind="nonzero_constant_equation",source=source,residual=value,
                                       elimination=used),all_deps)
            return
        if len(row)>self.width or len(used)>=self.steps or len(self.table)>=self.max_pivots or any(k in self.table for k in row):
            self.stats["row_reductions_deferred_by_limits"]+=1
            return
        key=max(row); c=row.pop(key)
        self.table[key]=value/c,{k:v/c for k,v in row.items()}
        self.proofs[key]=(dict(pivot=key,coefficient_before_normalization=c,source=source,elimination=used),all_deps)
        self.stats["new_pivots_"+source["kind"]]+=1

    def fixed(self,form):
        value,row,used=self.reduce(form)
        return None if row else (value,tuple(k for k,c in used))

    def certificate(self,roots):
        take=set(roots)
        work=list(roots)
        while work:
            key=work.pop()
            for dep in self.proofs[key][1]:
                if dep not in take:
                    take.add(dep);work.append(dep)
        # Insertion order is a valid proof order. Each annihilator's fixed
        # principal entries depend only on earlier pivots included here.
        return [e for k,(e,deps) in self.proofs.items() if k in take]


def propagate(problem,known,args,conic):
    solver=Reduction(known,args.width,args.eliminations,args.pivots)
    rows=problem["equations"]
    stats=Counter()
    passes=[]
    seen=set()
    raw_names=set(known)|{""}
    blocks=[(bi,b) for bi,b in enumerate(problem["blocks"])
            if any(not f.keys()<=raw_names for i,row in enumerate(b["entries"]) for f in row[:i+1])]
    def failure(source,why,values,deps):
        raise Obstruction(dict(kind=why,source=source,fixed_values=values),deps)
    def null_equations(bi,M,support,weights,deps):
        for j in range(len(M)):
            source=dict(kind="psd_kernel",block_index=bi,support=list(support),weights=list(weights),column=j)
            key=(bi,support,tuple(weights),j)
            if key in seen or len(seen)>=args.kernel_rows:
                continue
            form=conic.plus(*(conic.times(w,M[i][j]) for i,w in zip(support,weights,strict=True)))
            if not form:
                continue
            seen.add(key)
            solver.equation(form,source,deps)
    obstruction=None
    try:
        for iteration in range(args.rounds):
            before=len(solver.table)
            # Descending and ascending orders make singleton implications
            # effective in either direction under the finite fill bound.
            source_order=range(len(rows)) if iteration%2==0 else reversed(range(len(rows)))
            for i in source_order:
                solver.equation(rows[i],dict(kind="original_equality",equation_index=i))
            after_eq=len(solver.table)
            for bi,block in blocks:
                M=block["entries"]; diag={}
                for i,line in enumerate(M):
                    got=solver.fixed(line[i])
                    if got is None:
                        continue
                    a,dep=got
                    stats["fixed_diagonal_visits"]+=1
                    diag[i]=a,dep
                    src=dict(block_index=bi,block=block["name"],indices=[i])
                    if a<0:
                        failure(src,"negative_fixed_diagonal",[a],dep)
                    if a==0 and len(M)>1:
                        null_equations(bi,M,(i,),(Q(1),),dep)
                for i,j in combinations(diag,2):
                    hit=solver.fixed(M[i][j])
                    if hit is None:
                        continue
                    b,db=hit
                    a,da=diag[i]; c,dc=diag[j]
                    det=a*c-b*b
                    deps=tuple(dict.fromkeys(da+db+dc))
                    stats["fixed_pair_visits"]+=1
                    if det<0:
                        failure(dict(block_index=bi,block=block["name"],indices=[i,j]),"negative_fixed_two_by_two",
                                [a,b,c],deps)
                    if det==0 and b and len(M)>2 and a>0:
                        null_equations(bi,M,(i,j),(b/a,Q(-1)),deps)
            passes.append(dict(round=iteration+1,pivots_before=before,pivots_after_equations=after_eq,
                               pivots_after_psd=len(solver.table),kernel_rows=len(seen)))
            if before==len(solver.table):
                break
    except Obstruction as exc:
        obstruction=dict(test=exc.record,pivot_derivation=solver.certificate(exc.dependencies))
        replay(problem,known,args,conic,obstruction)
        obstruction["source_derivation_independently_replayed"]=True
    return dict(status=("EXACT_RADIUS_INDEPENDENT_ORIGINAL_SDP_NONCOMPLETION" if obstruction else
                        "NO_RADIUS_INDEPENDENT_OBSTRUCTION_IN_BOUNDED_PROPAGATION"),
                all_stored_projected_coordinates_fixed_except_radius=True,radius_was_fixed=False,
                raw_original_blocks_touching_free_coordinates=len(blocks),statistics=dict(stats),
                pivots=len(solver.table),kernel_rows=len(seen),row_statistics=dict(solver.stats),
                completed_rounds=passes,obstruction=obstruction,full_feasibility_verified=False)


def replay(problem,known,args,conic,cert):
    """Rebuild just the cited derivation in order, using the named original rows."""
    old=Reduction(known,args.width,args.eliminations,args.pivots)
    def get_form(src):
        if src["kind"]=="original_equality":
            return problem["equations"][src["equation_index"]]
        assert src["kind"]=="psd_kernel"
        matrix=problem["blocks"][src["block_index"]]["entries"]
        support,weights,column=src["support"],src["weights"],src["column"]
        for i in support:
            entries=[old.fixed(matrix[i][j]) for j in support]
            assert all(hit is not None for hit in entries)
            assert sum(w*hit[0] for w,hit in zip(weights,entries,strict=True))==0
        return conic.plus(*(conic.times(w,matrix[i][column]) for i,w in zip(support,weights,strict=True)))
    def explicit_reduction(form,elimination):
        value=form.get("",Q(0))
        row={}
        for k,c in form.items():
            if k in known:
                value+=c*known[k]
            elif k and c:
                row[k]=c
        for key,amount in elimination:
            assert row.pop(key)==amount
            const,tail=old.table[key]
            value-=amount*const
            for k,v in tail.items():
                new=row.get(k,0)-amount*v
                if new:row[k]=new
                else:row.pop(k,None)
        return value,row
    for step in cert["pivot_derivation"]:
        val,row=explicit_reduction(get_form(step["source"]),step["elimination"])
        key=step["pivot"]
        assert key not in old.table
        c=row.pop(key)
        assert c==step["coefficient_before_normalization"]!=0
        old.table[key]=val/c,{k:v/c for k,v in row.items()}
    test=cert["test"]
    if test["kind"]=="nonzero_constant_equation":
        val,row=explicit_reduction(get_form(test["source"]),test["elimination"])
        assert not row and val==test["residual"]!=0
        return
    src=test["source"]
    matrix=problem["blocks"][src["block_index"]]["entries"]
    ids=src["indices"]
    vals=[old.fixed(matrix[i][j])[0] for h,i in enumerate(ids) for j in ids[h:]]
    assert vals==test["fixed_values"]
    if test["kind"]=="negative_fixed_diagonal":
        assert len(vals)==1 and vals[0]<0
    else:
        a,b,c=vals
        assert test["kind"]=="negative_fixed_two_by_two" and a*c<b*b


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--width",type=int,default=24)
    parser.add_argument("--eliminations",type=int,default=72)
    parser.add_argument("--pivots",type=int,default=28000)
    parser.add_argument("--kernel-rows",type=int,default=80000)
    parser.add_argument("--rounds",type=int,default=3)
    args=parser.parse_args()
    assert 1<=args.width<=64 and 1<=args.eliminations<=160 and 1<=args.pivots<=40000
    assert 1<=args.kernel_rows<=150000 and 1<=args.rounds<=5
    out=(ROOT/args.out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    from research.global_formulation import conic,solver_gate as gate
    paths=[Path(__file__).resolve(),ROOT/"scripts/check_compact_typed_reciprocal_completion.py",
           FIXTURE/"original_point.exact.json",FIXTURE/"result.json",PROJ/"model.json",FULL/"model.json",
           PROJ/"registration/result.json",FULL/"registration/result.json",Path(conic.__file__)]
    def bindings():
        return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in paths}
    before=bindings()
    for folder in (PROJ,FULL):
        gate.check_registered_input(before[str((folder/"model.json").relative_to(ROOT))],folder/"registration/result.json")
    verified=read(FIXTURE/"result.json")
    assert verified["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE"
    assert verified["original_point_sha256"]==before[str((FIXTURE/"original_point.exact.json").relative_to(ROOT))]
    point={k:Q(v) for k,v in read(FIXTURE/"original_point.exact.json").items()}
    del point[RADIUS]
    problem=conic.read_model(FULL/"model.json")
    set_full=set(problem["variables"])
    known={k:v for k,v in point.items() if k in set_full}
    assert RADIUS in set_full and RADIUS not in known
    result=propagate(problem,known,args,conic)
    assert bindings()==before
    conic.write_json(out,dict(source_sha256=before,shared_scalar_variables_fixed=len(known),
                     free_original_variables=len(set_full)-len(known),
                     limits={k:getattr(args,k) for k in ("width","eliminations","pivots","kernel_rows","rounds")},
                     accepted_bounds_changed=False,**result))
    print(result["status"],result["statistics"],"pivots",result["pivots"],flush=True)


if __name__=="__main__":
    main()
