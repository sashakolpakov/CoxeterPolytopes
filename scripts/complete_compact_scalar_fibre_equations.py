"""Solve the original fixed-scalar affine fibre and its forced zero PSD rows exactly."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from heapq import heapify, heappop, heappush
from pathlib import Path
import os
import sys

from check_compact_typed_reciprocal_completion import FULL,PROJ,FIXTURE,RADIUS
from register_compact_edge_dominance import ROOT,inherited_lock,read


class Limit(Exception):
    pass


class Impossible(Exception):
    def __init__(self,reason,ops,constant):
        self.reason,self.ops,self.constant=reason,ops,constant


class Basis:
    def __init__(self,known,frequency,fmpq):
        self.known=known
        self.frequency=frequency
        self.fmpq=fmpq
        self.zero=fmpq(0)
        self.key_to_id={}
        self.rows=[]
        self.proofs=[]
        self.operations=0
        self.storage=0
        self.stats=Counter()

    @lru_cache(maxsize=16384)
    def rational(self,q):
        return self.fmpq(q.numerator,q.denominator)

    def raw(self,f):
        val=self.rational(f.get("",Q(0)))
        unknown={}
        for k,q in f.items():
            if not k:
                continue
            c=self.rational(q)
            if k in self.known:
                val+=c*self.known[k]
            elif c:
                unknown[k]=c
        return val,unknown

    def eliminate(self,val,row):
        row=row.copy()
        ids=self.key_to_id
        queue=[ids[k] for k in row if k in ids]
        heapify(queue)
        queued=set(queue)
        ops=[]
        while queue:
            idx=heappop(queue)
            name,b,tail=self.rows[idx]
            c=row.pop(name,self.zero)
            if not c:
                continue
            val-=c*b
            ops.append((idx,c))
            self.operations+=len(tail)+1
            if self.operations>60_000_000 or len(row)>12000:
                raise Limit("sparse operation or active-row width bound")
            for k,x in tail.items():
                v=row.get(k,self.zero)-c*x
                if v:
                    row[k]=v
                    if k in ids and ids[k] not in queued:
                        assert ids[k]>idx
                        heappush(queue,ids[k]);queued.add(ids[k])
                else:
                    row.pop(k,None)
        return val,row,ops

    def insert(self,raw,reason):
        val,row,ops=self.eliminate(*raw)
        if not row:
            if val:raise Impossible(reason,ops,val)
            return
        key=min(row,key=lambda k:(k==RADIUS,self.frequency[k],k))
        c=row.pop(key)
        assert key not in self.key_to_id and all(k not in self.key_to_id for k in row)
        self.storage+=len(row)+len(ops)+len(reason.get("zero_diagonal_elimination",()))
        if self.storage>5_000_000:
            raise Limit("sparse coefficient and provenance storage bound")
        self.key_to_id[key]=len(self.rows)
        self.rows.append((key,val/c,{k:v/c for k,v in row.items()}))
        self.proofs.append((reason,ops,c))
        self.stats["pivots_"+reason["kind"]]+=1

    def point(self,names):
        pt={k:self.known.get(k,self.zero) for k in names}
        if RADIUS not in self.key_to_id:
            pt[RADIUS]=self.fmpq(1581)
        for key,b,tail in reversed(self.rows):
            pt[key]=-b-sum((v*pt[k] for k,v in tail.items()),self.zero)
        return pt

    def certificate(self,exc,problem):
        def deps(reason,ops):
            return {i for i,_ in ops}|{i for i,_ in reason.get("zero_diagonal_elimination",())}
        needed=deps(exc.reason,exc.ops)
        stack=list(needed)
        while stack:
            i=stack.pop()
            src,ops,_=self.proofs[i]
            addition=deps(src,ops)-needed
            needed.update(addition);stack.extend(addition)
        verified={}
        def replay(raw,ops):
            val,row=raw
            for i,c in ops:
                key,b,tail=verified[i]
                assert row.pop(key)==c
                val-=c*b
                for k,v in tail.items():
                    x=row.get(k,self.zero)-c*v
                    if x:row[k]=x
                    else:row.pop(k,None)
            return val,row
        def origin(reason):
            if reason["kind"]=="original_equality":
                return self.raw(problem["equations"][reason["index"]])
            assert reason["kind"]=="psd_zero_diagonal"
            M=problem["blocks"][reason["block_index"]]["entries"]
            i,j=reason["i"],reason["j"]
            val,row=replay(self.raw(M[i][i]),reason["zero_diagonal_elimination"])
            assert not row and not val
            return self.raw(M[i][j])
        proof=[]
        for i in sorted(needed):
            reason,ops,c=self.proofs[i]
            val,row=replay(origin(reason),ops)
            key=self.rows[i][0]
            assert row.pop(key)==c
            verified[i]=key,val/c,{k:v/c for k,v in row.items()}
            assert verified[i]==self.rows[i]
            proof.append(dict(id=i,pivot=key,source=reason,elimination=ops,normalization=c))
        val,row=replay(origin(exc.reason),exc.ops)
        assert val==exc.constant!=0 and not row
        return dict(derivation=proof,final_source=exc.reason,elimination=exc.ops,nonzero_constant=val)


def run(problem,known,args,fmpq):
    names=problem["variables"]
    frequency=Counter()
    solver=Basis(known,frequency,fmpq)
    raw_eq=[]
    for i,f in enumerate(problem["equations"]):
        raw=solver.raw(f)
        frequency.update(raw[1].keys())
        raw_eq.append((len(raw[1]),i,raw))
    kernel=set()
    seen_diagonals={}
    rounds=[]
    def checked_value(f,pt):
        return solver.rational(f.get("",Q(0)))+sum((solver.rational(v)*pt[k] for k,v in f.items() if k),solver.zero)
    try:
        for size,i,raw in sorted(raw_eq):
            solver.insert(raw,dict(kind="original_equality",index=i))
        del raw_eq
        # The remaining checks use every full source block of order at least two.
        # A diagonal that vanishes identically in this fibre forces its entire row.
        large=[(bi,b["entries"]) for bi,b in enumerate(problem["blocks"]) if len(b["entries"])>1]
        for sweep in range(args.rounds):
            old=len(solver.rows)
            for bi,M in large:
                for i,line in enumerate(M):
                    if (bi,i) in seen_diagonals:
                        continue
                    v,row,ops=solver.eliminate(*solver.raw(line[i]))
                    if row or v:
                        continue
                    seen_diagonals[bi,i]=ops
                    for j,f in enumerate(line):
                        key=bi,min(i,j),max(i,j)
                        if not f or key in kernel:continue
                        kernel.add(key)
                        solver.insert(solver.raw(f),dict(kind="psd_zero_diagonal",block_index=bi,
                                      i=i,j=j,zero_diagonal_elimination=ops))
            rounds.append(dict(sweep=sweep+1,pivots_before=old,pivots_after=len(solver.rows)))
            if len(solver.rows)==old:break
    except Impossible as exc:
        return dict(status="EXACT_RADIUS_FREE_AFFINE_NONCOMPLETION",
                    original_equation_count=len(problem["equations"]),fixed_radius=False,
                    independently_replayed_proof=solver.certificate(exc,problem))
    except Limit as exc:
        return dict(status="AFFINE_FIBRE_RESOURCE_BOUND_REACHED",reason=str(exc),pivots=len(solver.rows),
                    operations=solver.operations,storage=solver.storage)
    pt=solver.point(names)
    assert all(pt[k]==v for k,v in known.items())
    assert all(not checked_value(f,pt) for f in problem["equations"])
    for bi,i,j in kernel:
        assert not checked_value(problem["blocks"][bi]["entries"][i][j],pt)
    nscalar=failcount=0
    most_negative=[]
    for i,block in enumerate(problem["blocks"]):
        if len(block["entries"])!=1:continue
        nscalar+=1
        v=checked_value(block["entries"][0][0],pt)
        if v<0:
            failcount+=1
            most_negative.append((v,i,block["name"]))
            if len(most_negative)>64:most_negative=sorted(most_negative)[:24]
    nonzero={k:str(v) for k,v in pt.items() if v}
    assert all(pt[k]==fmpq(nonzero.get(k,"0")) for k in names)
    return dict(status="EXACT_RADIUS_FREE_AFFINE_COMPLETION",fixed_radius=False,
                resulting_radius=pt[RADIUS],zero_diagonal_sweeps=rounds,
                zero_diagonal_fixed_point=not rounds or rounds[-1]["pivots_before"]==rounds[-1]["pivots_after"],
                original_equations_verified=len(problem["equations"]),certified_zero_diagonals=len(seen_diagonals),
                certified_zero_psd_entries_verified=len(kernel),pivots=len(solver.rows),basis_counts=dict(solver.stats),
                residual_free_variables=len(names)-len(known)-len(solver.rows),operations=solver.operations,storage=solver.storage,
                original_scalar_inequalities_tested=nscalar,original_scalar_inequalities_failed=failcount,
                worst_scalar_failures_on_this_assignment=sorted(most_negative)[:24],
                affine_witness_nonzero=nonzero if args.save_point else None,omitted_witness_coordinates_are_zero=True,
                full_sdp_feasibility_verified=False)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the bounded scientific watchdog with --parent-lock")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--save-point",action="store_true")
    parser.add_argument("--rounds",type=int,default=3)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    assert out.parent==ROOT/"results" and not out.exists() and 1<=args.rounds<=5
    from flint import fmpq
    from research.global_formulation import conic,solver_gate as gate
    files=[Path(__file__).resolve(),ROOT/"scripts/check_compact_typed_reciprocal_completion.py",Path(conic.__file__),
           FULL/"model.json",PROJ/"model.json",FULL/"registration/result.json",PROJ/"registration/result.json",
           FIXTURE/"result.json",FIXTURE/"original_point.exact.json"]
    def pin():
        return {str(p.relative_to(ROOT)):gate.file_digest(p) for p in files}
    initial=pin()
    for folder in (PROJ,FULL):
        gate.check_registered_input(initial[str((folder/"model.json").relative_to(ROOT))],folder/"registration/result.json")
    cert=read(FIXTURE/"result.json")
    assert cert["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE"
    assert cert["original_point_sha256"]==initial[str((FIXTURE/"original_point.exact.json").relative_to(ROOT))]
    problem=conic.read_model(FULL/"model.json")
    names=set(problem["variables"])
    pt=read(FIXTURE/"original_point.exact.json")
    known={k:fmpq(v) for k,v in pt.items() if k!=RADIUS and k in names}
    expected=set(pt).intersection(names)-{RADIUS}
    assert expected==known.keys() and RADIUS not in known
    result=run(problem,known,args,fmpq)
    assert initial==pin()
    def plain(obj):
        if isinstance(obj,dict):return {k:plain(v) for k,v in obj.items()}
        if isinstance(obj,(tuple,list)):return [plain(v) for v in obj]
        if isinstance(obj,fmpq):return str(obj)
        return obj
    conic.write_json(out,dict(source_sha256=initial,projected_point_sha256=cert["original_point_sha256"],
                     shared_original_coordinates_fixed=len(known),accepted_bounds_changed=False,**plain(result)))
    print(result["status"],"pivots",result.get("pivots"),"scalar failures",result.get("original_scalar_inequalities_failed"),flush=True)


if __name__=="__main__":
    main()
