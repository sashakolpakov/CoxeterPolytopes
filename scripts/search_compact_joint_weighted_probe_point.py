"""Search for a full H9 primal also satisfying all 922 joint Lorentz and 36,812 product tests."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
import json
import os
from pathlib import Path
import sys
from time import monotonic

from flint import fmpq,fmpq_mat
from complete_compact_diameter_pair import completion
from check_compact_diameter_interior_edge_probes import price
from register_compact_endpoint_weighted_heights import BASE,CHILD,weights,blocks
from solve_compact_distance_lp import ROOT,inherited_lock


@lru_cache(maxsize=20000)
def fp(v):
    return fmpq(v.numerator,v.denominator)


def main():
    start=monotonic();os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.set_int_max_str_digits(200000)
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--seconds",type=int,default=240);ap.add_argument("--resume",type=Path)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve(); child=ROOT/CHILD; parent=ROOT/BASE
    if not __debug__ or out.exists() or out.parent!=child:raise ValueError("Use a fresh child output")
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_diameter_pair as pair,compact_nine_traces as traces
    def read(f):return json.loads(f.read_bytes())
    record=read(child/"literal1/result.json");ch=gate.file_digest(child/"model.json")
    assert record["model_sha256"]==ch and record["status"]=="EXACT_FULL_ORIGINAL_H9_SDP_PRIMAL_REPLAY"
    gate.check_registered_input(ch,child/"registration/result.json")
    retention=read(child/"registration/result.json")
    assert retention["parent_input_sha256"]==gate.file_digest(parent/"model.json")
    kept=retention["exact_retention"]
    assert (kept["all_original_cones_retained"],kept["all_original_equalities_retained"],
            kept["exact_principal_submatrix_retention"])==(182521,12940,[])
    path=child/"covarianceRepair1/original_point.exact.json"
    raw=read(path)
    assert conic.digest_bytes(conic.canonical(raw))==record["point_sha256"]
    assert all(type(v) in (int,str) for v in raw.values())
    old={k:Q(v) for k,v in raw.items()}
    src=parent.parent/"facetcountlinks1sdp/primal1"
    one={k:Q(v) for k,v in read(src/"original_point.exact.json").items()}
    assert conic.digest_bytes(conic.canonical(one))==read(src/"result.json")["point_sha256"]
    out.mkdir()
    def progress(tag,**kw):
        e=dict(stage=tag,elapsed_seconds=round(monotonic()-start,3),**kw)
        with (out/"progress.jsonl").open("a") as f:f.write(json.dumps(conic.plain(e))+"\n")
        print(tag,kw.get("trial",""),round(monotonic()-start,2),flush=True)
    report=dict(parent_point=str(path.relative_to(ROOT)),parent_point_sha256=record["point_sha256"],
                parent_original_check_sha256=gate.file_digest(child/"literal1/result.json"),model_sha256=ch,
                worker_sha256=gate.file_digest(Path(__file__)),accepted_bounds_changed=False)
    I=range(9);ii=[(i,j) for i in I for j in range(i,9)]
    C=traces.trace_forms()[2]["D9"]; A=pair.metric("D9"); E=old["E_D9"];r=old["diameter_D9_D9_0_1"]
    assert E==1-r*r and old["flow_D9_mass"]==1
    h=[old[f"flow_D9_height_{i}"] for i in I]
    def matrix(point):return [[point[f"flow_D9_square_{min(i,j)}_{max(i,j)}"] for j in I] for i in I]
    H=matrix(old);H0=matrix(one); fs=list(weights("D9",C))
    fs=[(name,(-1+r/11 if name=="orthant" else constant),co) for name,constant,co in fs]
    def dot(a,b):return sum(v*w for v,w in zip(a,b))
    def mv(M,v):return [dot(row,v) for row in M]
    def norm(v):return dot(v,mv(C,v))
    def tm(M):return sum(M[i][j]*C[i][j] for i,j in product(I,repeat=2))
    def interpolate(K,J,u):return [[K[i][j]+u*(J[i][j]-K[i][j]) for j in I] for i in I]
    def active_margins(M):
        result={}
        for name,b0,b in fs:
            a=b0+dot(b,h);y=[b0*v+w for v,w in zip(h,mv(M,b))]
            assert a>=0
            result[name]=a*a*E-norm(y)
        return result
    T=interpolate(H0,H,Q(4,3))
    rays=[]
    for seedname,seed in [("certified",H),("original",H0)]:
        S=[[seed[i][j]-h[i]*h[j] for j in I] for i in I]
        for size in (1,2,3):
            for labels in combinations(range(3),size):
                J=[row[:] for row in S]
                for idx in labels:
                    b=fs[idx][2]; sb=mv(J,b);var=dot(b,sb)
                    assert var>=0
                    if var: J=[[J[i][j]-sb[i]*sb[j]/var for j in I] for i in I]
                if tm(J)<=0:continue
                ratio=tm(S)/tm(J)
                dst=[[h[i]*h[j]+ratio*J[i][j] for j in I] for i in I]
                rays.append((seedname+"_"+"_".join(fs[i][0] for i in labels),seed,dst))
    # Exact rational grid plus the exact univariate receipt's proposals for the first ray.
    # Rank rays by the smallest change from the already verified complete parent,
    # running one proposal from each ray before using more proposals from a ray.
    ranked=[]
    for tag,K,J in rays:
        e0=active_margins(K);e1=active_margins(J);mid=active_margins(interpolate(K,J,Q(1,2)))
        co={name:(e0[name],4*mid[name]-3*e0[name]-e1[name],2*(e1[name]+e0[name]-2*mid[name])) for name in e0}
        allowed=set()
        allowed.update(Q(j,64) for j in range(1,65))
        valid=[a for a in allowed if all(c0+a*(c1+a*c2)>=0 for c0,c1,c2 in co.values())]
        if not valid:continue
        d=lambda a:sum(abs(K[i][j]+a*(J[i][j]-K[i][j])-H[i][j]) for i,j in ii)
        seq=sorted(valid,key=d)
        picks=[seq[0],seq[len(seq)//2],seq[-1],*seq[1:4]]
        for offset,a in enumerate(dict.fromkeys(picks)):
            ranked.append((0 if tag=="original_ray" else offset+1,d(a),tag,a,K,J))
    ranked.sort(key=lambda v:v[:4])
    progress("weighted_ray_screen",rays=len(rays),candidate_count=len(ranked))
    if not ranked:
        conic.write_json(out/"result.json",dict(report,status="NO_TESTED_RAY_PASSES_THE_WEIGHTED_CONES"));return
    prepared=child.parent/"retainedopen1sdp/ready"
    assert gate.verify_native(prepared/"input.dat-s",prepared/"solver_ready.json")["frozen_input_sha256"]==gate.file_digest(prepared.parent/"model.json")
    subs={k:{j:Q(v) for j,v in e.items()} for k,e in read(prepared/"equilibrated_substitutions.exact.json").items()}
    assert conic.digest_bytes(conic.canonical(subs))==read(prepared/"result.json")["prepared_substitutions_sha256"]
    cols=[f"flow_D9_square_{i}_{j}" for i,j in ii];at={v:i for i,v in enumerate(cols)}
    assert all(subs[k]=={k:Q(1)} for k in cols)
    updates=[(k,[(at[j],v) for j,v in e.items() if j in at]) for k,e in subs.items() if set(e).intersection(cols)]
    full=conic.read_model(child/"model.json");extra=blocks(conic,pair,traces)
    assert full["blocks"][-12:]==extra and set(full["variables"])==set(old)
    cell=pair.cell("diameter_D9_D9",A,C,A,C,True,("D9","D9"));idx=cell["coord"]
    inverse=traces.trace_forms()[2];cell_data={}
    for l,t in combinations_with_replacement(pair.TYPES,2):
        tag=(l+"_"+t).replace(":","_")
        frame=pair.cell("diameter_"+tag,pair.metric(l),inverse[l],pair.metric(t),inverse[t],l==t,(l,t))
        cell_data[tag]=(l,t,frame["coord"])
    epigraph={}
    for blk in full["blocks"]:
        name=blk["name"]
        if "_edge_capacity_" in name and name.endswith("_schur"):
            k=name[:-6];e=blk["entries"][0][0]
            assert e[k]==1
            epigraph[k]={j:-v for j,v in e.items() if j!=k}
    assert len(epigraph)==486
    possible={key for key,_ in updates}|set(cell["coordinates"])|set(epigraph)
    def changes(e):return not possible.isdisjoint(e)
    eqs=[(k,e) for k,e in zip(full["metadata"]["equality_labels"],full["equations"],strict=True) if changes(e)]
    scs=[];psds=[]
    for blk in full["blocks"]:
        m=blk["entries"]
        if not any(changes(e) for row in m for e in row):continue
        if len(m)==1:scs.append((blk["name"],m[0][0]))
        else:psds.append(blk)
    psds.sort(key=lambda b:len(b["entries"]))
    progress("indexed_changed_original_constraints",equalities=len(eqs),scalars=len(scs),matrices=len(psds))
    done=set()
    if args.resume:
        previous=(ROOT/args.resume).resolve()
        assert previous.parent==child and previous!=out
        oldres=read(previous/"result.json")
        assert oldres["model_sha256"]==ch and oldres["parent_point_sha256"]==report["parent_point_sha256"]
        done.update(oldres["completed_proposals"])
    rejected={};trial=0;winner=None
    def evaluate(e,values):
        return sum((values[k] if v==1 else -values[k] if v==-1 else fp(v)*values[k] for k,v in e.items()),fmpq(0))
    for _,_,tag,u,K,J in ranked:
        if monotonic()-start>=args.seconds:break
        M=interpolate(K,J,u);vec=[M[i][j] for i,j in ii];key=conic.digest_bytes(conic.canonical(vec))
        if key in done:continue
        trial+=1; progress("proposal",trial=trial,ray=tag,alpha=u)
        assert tm(M)==E and min(active_margins(M).values())>=0
        point=dict(old);delta=[M[i][j]-H[i][j] for i,j in ii]
        for k,terms in updates:point[k]+=sum(v*delta[j] for j,v in terms)
        joint,L=completion(h,M,A,E,"product_with_residual",cell)
        for j in range(cell["size"]):
            if j!=1:joint[idx(1,j)]=r*joint[idx(0,j)]
        point.update(joint);values={k:fp(x) for k,x in point.items()};values[""]=fmpq(1)
        for k,e in epigraph.items():
            v=max(fmpq(0),evaluate(e,values));values[k]=v;point[k]=Q(int(v.numerator),int(v.denominator))
        assert all(k in possible or v==old[k] for k,v in point.items())
        bad=next((k for k,e in eqs if evaluate(e,values)),None)
        if bad is None:bad=next((k for k,e in scs if evaluate(e,values)<0),None)
        if bad is None:
            for blk in psds:
                name=blk["name"];m=blk["entries"]
                if name=="diameter_D9_D9_moment":
                    # Independent random F,G with mean h and covariance M-hh^T.
                    # Define Z_ij=F_i G_j/E+U_ij where the independent centred
                    # U has covariance r^2/(n-1) times L tensor L. The registered
                    # matrix equals the moment matrix of (1,r,F,G,Z).
                    try:
                        conic.psd_pivots([[M[i][j]-h[i]*h[j] for j in I] for i in I]);conic.psd_pivots(L)
                    except ValueError:
                        bad=name;break
                    assert all(m[i][j]=={idx(i,j):1} and point[idx(i,j)]==joint[idx(i,j)]
                               for i in range(len(m)) for j in range(len(m)))
                    continue
                exact=fmpq_mat([[evaluate(e,values) for e in row] for row in m])
                assert exact==exact.transpose()
                if any(x<0 for x in (-exact).charpoly().coeffs()):
                    bad=name;break
        if bad is None:
            pricing={}
            for tag1,(l,t,coord) in cell_data.items():
                moment=fmpq_mat([[values[coord(i,j)] for j in range(101)] for i in range(101)])
                pricing[tag1]=price(moment,(l,t),(inverse[l],inverse[t]))
            failures=[(cell_name,data) for cell_name,data in pricing.items() if data["product_violations"] or data["lorentz_violations"]]
            if failures:
                cell_name,data=failures[0];bad="joint_pricing_"+cell_name+"_"+str((data["worst_lorentz"] or data["worst_products"])[0][1:])
            else:
                assert sum(x["lorentz_rows"] for x in pricing.values())==922 and sum(x["product_rows"] for x in pricing.values())==36812
                conic.write_json(out/"joint_pricing.json",pricing)
        done.add(key)
        if bad:
            rejected[bad]=rejected.get(bad,0)+1
            progress("exact_original_rejection",trial=trial,row=bad,sha256=key)
            continue
        # Independently test even newly added blocks that were identically
        # zero throughout the changing coordinates.
        for blk in extra:conic.psd_pivots([[conic.value(e,point) for e in row] for row in blk["entries"]])
        winner=point;report.update(ray=tag,alpha=u,active_margins=active_margins(M))
        break
    report.update(completed_proposals=sorted(done),rejected=rejected,changed_original_rows_retested=dict(
                  equalities=len(eqs),scalars=len(scs),matrices=len(psds)),elapsed_seconds=monotonic()-start)
    if winner:
        conic.write_json(out/"original_point.exact.json",winner)
        saved={k:Q(v) for k,v in read(out/"original_point.exact.json").items()};assert saved==winner
        report.update(status="EXACT_FULL_H9_ENDPOINT_SDP_AND_ALL_JOINT_PROBE_TESTS_FEASIBLE",
                    point_sha256=conic.digest_bytes(conic.canonical(winner)),original_equations=len(full["equations"]),
                    original_cones=len(full["blocks"]),original_variables=len(winner),additional_joint_Lorentz_tests=922,additional_product_tests=36812)
    else:report["status"]="NO_FULL_POINT_IN_COMPLETED_COVARIANCE_PROPOSALS"
    conic.write_json(out/"result.json",report)
    print(report["status"],trial,rejected,flush=True)


if __name__=="__main__":main()
