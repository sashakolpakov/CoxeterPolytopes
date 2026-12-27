"""Propose trace-preserving height covariances; replay a passing proposal on the full H9 input."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
import json
import os
from pathlib import Path
import sys

from complete_compact_diameter_pair import completion
from register_compact_diameter_probe_hodge import BASE, CHILD
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(200000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    out=(ROOT/p.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as pair
    from research.global_formulation import compact_nine_traces as traces,compact_diameter_spherical_edge_capacity as edges
    import numpy as np
    from scipy.optimize import linprog
    def read(path):
        return json.loads(path.read_bytes())
    source=ROOT/BASE/"primal1/original_point.exact.json"
    old={k:Q(v) for k,v in read(source).items()}
    assert conic.digest_bytes(conic.canonical(old))==read(source.parent/"result.json")["point_sha256"]
    child=ROOT/CHILD
    digest=gate.file_digest(child/"model.json")
    gate.check_registered_input(digest,child/"registration/result.json")
    prepared=ROOT/BASE.parent/"retainedopen1sdp"/"ready"
    info=read(prepared/"result.json")
    assert gate.verify_native(prepared/"input.dat-s",prepared/"solver_ready.json")["frozen_input_sha256"]==gate.file_digest(prepared.parent/"model.json")
    reduced=conic.read_model(prepared/"equilibrated.exact.json")
    subs={k:{j:Q(v) for j,v in e.items()} for k,e in read(prepared/"equilibrated_substitutions.exact.json").items()}
    assert conic.digest_bytes(conic.canonical(reduced))==info["prepared_matrix_sha256"]
    assert conic.digest_bytes(conic.canonical(subs))==info["prepared_substitutions_sha256"]
    free={k:old[k]/subs[k][k] for k in reduced["variables"]}
    assert all(set(subs[k])=={k} for k in free)
    I=range(9)
    ij=list(combinations_with_replacement(I,2))
    cols=[f"flow_D9_square_{i}_{j}" for i,j in ij]
    nd=len(ij)
    at={k:i for i,k in enumerate(cols)}
    active=set(cols)
    assert all(subs[k]=={k:Q(1)} for k in cols)
    A=pair.metric("D9"); C=traces.trace_forms()[2]["D9"]
    h=[old[f"flow_D9_height_{i}"] for i in I]
    H=[[old[f"flow_D9_square_{min(i,j)}_{max(i,j)}"] for j in I] for i in I]
    E=old["E_D9"];r=old["diameter_D9_D9_0_1"]
    assert E==1-r*r
    # Constant reciprocal diameter makes E[Lr]=r E[L] throughout this slice.
    u=Q(313,1000); c=(1+4*u*u)/(1-4*u*u); s=2*u/(1-4*u*u)
    base=1-c; b=[s*x for x in C[1]]
    mass=base+sum(x*y for x,y in zip(b,h))
    def hodge(H):
        y=[base*h[j]+sum(H[i][j]*b[i] for i in I) for j in I]
        return mass*mass*(1-r*r)-sum(y[i]*C[i][j]*y[j] for i,j in product(I,repeat=2))
    trace=[C[i][j]*(1+(i!=j)) for i,j in ij]
    # Exact inequalities convention: row(x) >= rhs. Variables are height products.
    rows=[]
    proof_vectors={}
    def append(name,co,rhs): rows.append((name,co,rhs))
    for blk in reduced["blocks"]:
        if len(blk["entries"])!=1:
            continue
        row=blk["entries"][0][0]
        co={at[k]:v for k,v in row.items() if k in at}
        if co:
            rhs=-conic.value({k:v for k,v in row.items() if k not in at},free)
            append(blk["name"],co,rhs)
    for sign in (-1,1):
        append("trace"+str(sign),{k:sign*v for k,v in enumerate(trace) if v},sign*E)
    for k in range(nd):
        append("height_product_nonnegative_"+str(k),{k:Q(1)},Q(0))
        append("height_product_upper_"+str(k),{k:Q(-1)},Q(-1))
    def tangent(direction):
        norm=sum(direction[i]*A[i][j]*direction[j] for i,j in product(I,repeat=2))
        rhs=2*base*sum(direction[i]*h[i] for i in I)-mass*(1-r*r+norm)
        co={k:-2*(direction[j]*b[i]+(direction[i]*b[j] if i!=j else 0)) for k,(i,j) in enumerate(ij)}
        name="Hodge_tangent_"+str(len(rows))
        proof_vectors[name]=direction
        append(name,co,rhs)
    def separate(M):
        y=[base*h[j]+sum(M[i][j]*b[i] for i in I) for j in I]
        v=[sum(C[i][j]*y[j] for j in I)/mass for i in I]
        tangent([Q(round(x*10**6),10**6) for x in v])
    separate(H)
    scalar_count=len(rows)
    record=dict(registered_model_sha256=digest,source_sha256=gate.file_digest(source),fixed_height_means=h,
                source_schur_margin=hodge(H),initial_rows=scalar_count)
    # This is a primal proposal on 45 selected coordinates of the donor's
    # previously certified normalization. No production SDP is launched.
    # If phase one fails, positive combinations of the exact rows can certify
    # failure on this stated slice only.
    def phase():
        m=len(rows)
        aa=np.zeros((m,nd+1));bb=np.zeros(m);scales=[]
        for i,(_,co,rhs) in enumerate(rows):
            scale=max([abs(v) for v in co.values()]+[abs(rhs),Q(1,10**12)])
            scales.append(scale)
            for k,x in co.items():aa[i,k]=-float(x/scale)
            aa[i,-1]=-1
            bb[i]=-float(rhs/scale)
        result=linprog([0.0]*nd+[1.0],A_ub=aa,b_ub=bb,bounds=[(None,None)]*nd+[(0,None)],method="highs",
                    options={"time_limit":12,"dual_feasibility_tolerance":1e-9,"primal_feasibility_tolerance":1e-9})
        if not result.success:return None,None
        records=[]
        for scale in (10**7,10**12):
            weights={i:Q(max(0,round(-v*scale)),scale)/scales[i] for i,v in enumerate(result.ineqlin.marginals) if -v*scale>=0.5}
            sums=[Q(0)]*nd;rhs=Q(0)
            for i,w in weights.items():
                for k,v in rows[i][1].items():sums[k]+=w*v
                rhs+=w*rows[i][2]
            # With 0<=x_i<=1, the weighted left hand side is <=sum positive coefficients.
            if rhs>sum(max(v,0) for v in sums):
                return None,dict(positive_deficit=rhs-sum(max(v,0) for v in sums),
                    rows=[dict(name=rows[i][0],coefficients=rows[i][1],rhs=rows[i][2],weight=w) for i,w in weights.items()])
        # Among feasible slice proposals choose the closest perturbation
        # of the verified old covariance. Extreme zero-objective solutions
        # unnecessarily perturb unrelated positive semidefinite blocks.
        trial=result.x[:nd]
        if result.x[-1]<1.e-8:
            aug=np.zeros((len(rows)+2*nd,nd+1))
            aug[:len(rows),:nd]=aa[:,:nd]
            rhs2=np.zeros(len(aug)); rhs2[:len(rows)]=bb
            # A tangential boundary can strand rounded proposals just outside
            # the Schur cone. Ask for a small interior margin on proposals
            # only. The Farkas test above always uses the original inequalities.
            for k,(name,_,_) in enumerate(rows):
                if name.startswith("Hodge_tangent_"):
                    rhs2[k]-=2.e-7
            for k,(i,j) in enumerate(ij):
                scale=max(abs(float(H[i][j])),0.002)
                aug[len(rows)+2*k,k]=1
                aug[len(rows)+2*k+1,k]=-1
                aug[len(rows)+2*k:len(rows)+2*k+2,-1]=-scale
                rhs2[len(rows)+2*k]=float(H[i][j])
                rhs2[len(rows)+2*k+1]=-float(H[i][j])
            close=linprog([0.0]*nd+[1.0],A_ub=aug,b_ub=rhs2,bounds=[(None,None)]*nd+[(0,None)],method="highs",
                          options={"time_limit":12,"dual_feasibility_tolerance":1e-9,"primal_feasibility_tolerance":1e-9})
            if close.success:
                trial=close.x[:nd]
        vals=[Q(round(x*10**12),10**12) for x in trial]
        vals[0]+=(E-sum(x*t for x,t in zip(vals,trace)))/trace[0]
        by={k:x for k,x in zip(ij,vals)}
        return [[by[min(i,j),max(i,j)] for j in I] for i in I],None
    S=[[H[i][j]-h[i]*h[j] for j in I] for i in I]
    sb=[sum(S[i][j]*b[j] for j in I) for i in I]
    var=sum(x*y for x,y in zip(b,sb))
    J=[[S[i][j]-sb[i]*sb[j]/var for j in I] for i in I]
    cost=lambda m:sum(C[i][j]*m[i][j] for i,j in product(I,repeat=2))
    ratio=cost(S)/cost(J)
    proposals=[]
    for alpha in (Q(1,16),Q(1,8),Q(1,4),Q(1,3),Q(1,2),Q(3,4),Q(1)):
        proposals.append((str(alpha),[[H[i][j]+alpha*(ratio*J[i][j]-S[i][j]) for j in I] for i in I]))
    failures=Counter(); feasible=None; witness=None; lps=0; target=None; cell=None
    for trial in range(32):
        if proposals:
            label,M=proposals.pop(0)
        else:
            lps+=1
            M,cert=phase()
            if cert:
                record.update(status="EXACT_FIXED_MEANS_COVARIANCE_SLICE_INFEASIBLE",farkas=cert);break
            if M is None:
                break
            label=f"linear_proposal_{lps}"
        if hodge(M)<0:
            separate(M);failures["probe Hodge"]+=1;continue
        vals=[M[i][j] for i,j in ij]
        if any(sum(co[k]*vals[k] for k in co)<rhs-Q(1,10**9) for _,co,rhs in rows):
            failures["inherited scalar"]+=1;continue
        test=dict(free)
        test.update(zip(cols,vals))
        # Separate failed inherited moment blocks at this proposed matrix.
        import numpy.linalg as la
        found=0; min_scalar=0
        for blk in reduced["blocks"]:
            entries=blk["entries"]
            if len(entries)==1 or not any(active.intersection(row) for rs in entries for row in rs):
                continue
            W=np.array([[float(conic.value(e,test)) for e in rs] for rs in entries])
            eig,v=la.eigh(W)
            if eig[0]>=-1e-10:continue
            vec=[Q(round(x*10**6),10**6) for x in v[:,0]]
            row=conic.plus(*(conic.times(vec[i]*vec[j]*(1+(i!=j)),entries[i][j]) for i in range(len(vec)) for j in range(i+1)))
            co={at[k]:v for k,v in row.items() if k in at}
            rhs=-conic.value({k:v for k,v in row.items() if k not in at},free)
            if co and sum(v*vals[k] for k,v in co.items())<rhs:
                append("psd_"+blk["name"]+"_"+str(lps)+"_"+label,co,rhs)
                proof_vectors[rows[-1][0]]=vec
                found+=1
                if found>=8: break
        if found:
            failures["inherited PSD"]+=1;continue
        if target is None:
            target=conic.read_model(child/"model.json")
            cell=pair.cell("diameter_D9_D9",A,C,A,C,True,("D9","D9"))
        trialpoint=dict(old)
        # The high-energy donor has undergone angular-table repairs. Add
        # the change induced by the previous reduction to preserve those
        # independent allocations.
        for k,expr in subs.items():
            delta=sum(v*(test[j]-free[j]) for j,v in expr.items() if j in active)
            if delta: trialpoint[k]+=delta
        joint,_=completion(h,M,A,E,"product_with_residual",cell)
        trialpoint.update(joint)
        idx=cell["coord"]
        for j in range(cell["size"]):
            if j!=1:trialpoint[idx(1,j)]=r*trialpoint[idx(0,j)]
        trialpoint,edge=edges.lift(target,trialpoint)
        try:
            checked=conic.check_point(target,trialpoint)
        except ValueError as err:
            failures["full original: "+str(err)[:170]]+=1;continue
        witness=trialpoint;feasible=checked
        record.update(status="EXACT_PROBE_HODGE_FEASIBLE",label=label,margin=hodge(M));break
    record.setdefault("status","NO_VERIFIED_REPAIR_IN_BOUNDED_SEARCH")
    record.update(lp_proposals=lps,final_rows=len(rows),rejected=dict(failures),separation_directions=proof_vectors)
    out.mkdir()
    if feasible:
        conic.write_json(out/"original_point.exact.json",witness)
        conic.write_json(out/"original_check.json",feasible)
        record.update(point_sha256=feasible["candidate_sha256"],cones=len(feasible["blocks"]))
    conic.write_json(out/"result.json",record)
    print(record["status"],lps,dict(failures),flush=True)


if __name__=="__main__":main()
