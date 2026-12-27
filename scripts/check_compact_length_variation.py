"""Rational perturbations of one edge distribution with a common covariance contraction.

No tests on tentative assignments can certify infeasibility. A successful
assignment and the lower certificate are rechecked against the original cones.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import os
import sys

from check_compact_polygon_extension import read,solve,centres,Z,O,ROOT


def fit(point,n,epsilon,spectrum,d):
    I=range(n)
    L,_=d.correlations(("A",n))
    def term(i,j):
        return point[f"time_product_A{n}_{min(i,j)}_{max(i,j)}"]
    def T(i):
        return point[f"T_A{n}_{i}"]
    nodes={}
    weights={}
    ans={}
    for i in I:
        prefix=f"A{n}_{i}"
        t,w,y,a=T(i),point["W_"+prefix],point["Y_"+prefix],term(i,i)
        u,v=spectrum.gauss(O,t,w,y)
        z=(u-epsilon,u+epsilon,v-epsilon,v+epsilon)
        if not 0<z[0]<z[1]<z[2]<z[3]<1:
            return
        def h(q):
            x=spectrum.time(q)
            return O,x,spectrum.reverse(q),x*x
        p=solve(list(zip(*(h(g) for g in z))),[O,t,1-2*y,a])
        if not p or min(p)<=0:
            return
        weights[i]=p
        nodes[i]=z
        ans["W_"+prefix]=sum(x*v for x,v in zip(z,p,strict=True))
        ans["angle_third_"+prefix]=sum(x**3*v/(1+x*x)**2 for x,v in zip(z,p,strict=True))
    # The same contraction at every pair preserves PSD of the time covariance.
    low,high=Z,O
    report=[]
    for i,j in permutations(I,2):
        k=L[i][j]
        slope=(term(i,j)-T(i)*T(j))/(term(i,i)-T(i)**2)
        times=[spectrum.time(u) for u in nodes[i]]
        for u in times:
            t=(u-T(i))*slope
            for a,b in ((u*T(j)-k,u*t),(1-T(j),-t)):
                if b>0:
                    low=max(low,-a/b)
                if b<0:
                    high=min(high,-a/b)
        vals=[x*T(j)-k for x in times]
        if abs(i-j)==1:
            report.append((i,j,*(round(float(x),8) for x in (times[0],times[-1],min(vals),slope))))
    print("support",epsilon,report[:5],float(low),float(high),flush=True)
    return (ans,nodes,weights,low,high)


def corrections(times,mass,v,mean,cross,k,jsecond):
    """Shift conditional values only as needed to make t v >= k.

    For each of the four choices, impose equality at a low node and
    preserve the first two mixed observations on the other nodes.
    """
    def valid(x):
        return (all(k<=t*y and y<=1 for t,y in zip(times,x,strict=True))
                and sum(p*y*y for p,y in zip(mass,x,strict=True))<=jsecond)
    if valid(v):
        return v
    for mask in (1,3,2,4,8,12,5,9,6,10):
        x=[k/t if (mask>>i)&1 else y for i,(t,y) in enumerate(zip(times,v,strict=True))]
        keep=[i for i in range(4) if not ((mask>>i)&1)]
        moments=[sum(mass[i]*times[i]**j for i in keep) for j in range(3)]
        a=mean-sum(p*y for p,y in zip(mass,x,strict=True))
        b=cross-sum(p*t*y for p,t,y in zip(mass,times,x,strict=True))
        u,w=solve([moments[:2],moments[1:]],[a,b])
        for i in keep:
            x[i]+=u+w*times[i]
        if valid(x):
            return x
    return v


def trial(pt,n,law,coef,spect,d,projected):
    s,N,P,_,_=law
    out=dict(s)
    L,_=d.correlations(("A",n))
    def T(i):
        return pt[f"T_A{n}_{i}"]
    for i,j in permutations(range(n),2):
        key=f"time_product_A{n}_{min(i,j)}_{max(i,j)}"
        t=T(i)
        cov=coef*(pt[key]-t*T(j))
        y=out[key]=t*T(j)+cov
        b=cov/(pt[f"time_product_A{n}_{i}_{i}"]-t*t)
        times=[spect.time(x) for x in N[i]]
        values=[T(j)+b*(u-t) for u in times]
        if projected:
            values=corrections(times,P[i],values,T(j),y,L[i][j],pt[f"time_product_A{n}_{j}_{j}"])
        assert sum(p*z for p,z in zip(P[i],values,strict=True))==T(j)
        assert sum(p*u*z for p,u,z in zip(P[i],times,values,strict=True))==y
        for k in range(3):
            out[f"neighbour_A{n}_{i}_{j}_{k}"]=sum(
                p*z*x**k/(1+x*x)**2 for p,x,z in zip(P[i],N[i],values,strict=True))
    return out


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog")
    parser=ArgumentParser()
    parser.add_argument("--dimension",type=int,required=True,choices=[9,10])
    parser.set_defaults(role="sdp")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_distances as d
    from research.global_formulation import compact_contact_spectrum as spectrum
    from research.global_formulation.compact_distance_coupling import verify_lower
    import check_compact_flow_covariance_witness as ancestor
    n=args.dimension
    base=ROOT/"results"/"compact_distance_20261223"/f"n{n}"
    path=base/("poly1"+args.role)
    seed=ROOT/"results"/f"compact_prpppair1{args.role}n{n}x1_data_20261223.json"
    source=read(seed)
    assert source["status"]=="RATIONAL_OPTIMUM_ATTAINED" and not args.output.exists()
    assert source["model"]==gate.file_digest(base/("pair1"+args.role)/"model.json")
    before=gate.file_digest(path/"model.json")
    gate.check_registered_input(before,path/"registration/result.json")
    P=conic.read_model(path/"model.json")
    obj={k:Q(v) for k,v in read(path/"objective.json").items()}
    ref={k:Q(v) for k,v in read(path/"reference.json").items()}
    lower=read(path/"lower.json")
    verify_lower(P,n,lower)
    goal=Q(lower["bound"])
    anchor={k:Q(v) for k,v in source["point"].items()}
    assert goal==1-conic.value(obj,anchor)
    assert anchor.keys()==ref.keys()
    result=dict(probe_sha256=gate.file_digest(Path(__file__).parent/"check_compact_polygon_extension.py"),status="EDGE_LAW_EXTENSION_OPEN",model=before,parent=gate.file_digest(seed),
                dimension=n,role=args.role,trials=[],accepted_bounds_changed=False,realization_claimed=False)
    tag=f"A{n}"
    group=(f"time_product_{tag}_",f"flow_{tag}_",f"X_{tag}_",f"centre_transverse_{tag}_",
           f"W_{tag}_",f"angle_third_{tag}_",f"neighbour_{tag}_")
    changed={k for k in anchor if k.startswith(group)}
    eqs=[(k,r) for k,r in zip(P["metadata"]["equality_labels"],P["equations"],strict=True)
         if changed.intersection(r)]
    blocks=[c for c in P["blocks"] if c["name"].startswith(("polygon_","interval_","joint_interval_","budget_","contact_"))
            or any(changed.intersection(r) for line in c["entries"] for r in line)]
    print(len(blocks),"affected cones",len(eqs),"equalities",flush=True)
    def evaluate(pt):
        errors=[(k,conic.value(r,pt)) for k,r in eqs if conic.value(r,pt)]
        for c in blocks:
            e=c["entries"]
            if len(e)==1:
                x=conic.value(e[0][0],pt)
                if x<0:
                    errors.append((c["name"],x))
            else:
                m=[[conic.value(r,pt) for r in line] for line in e]
                try:
                    conic.psd_pivots(m)
                except ValueError:
                    errors.append((c["name"],None))
        return errors

    def verify(pt,note):
        bad=evaluate(pt)
        record=dict(**note,violations=len(bad),first_violations=bad[:16])
        result["trials"].append(record)
        print(note["kind"],float(note["correlation"]),float(note["radius"]),len(bad),[a for a,b in bad[:6]],flush=True)
        if bad:
            return False
        checked=conic.check_point(P,pt)
        assert conic.value(obj,pt)==1-goal and before==gate.file_digest(path/"model.json")
        result.update(status="RATIONAL_OPTIMUM_ATTAINED",point=pt,exact_energy=goal,
                      candidate_sha256=checked["candidate_sha256"],blocks=len(checked["blocks"]),
                      equations=checked["equalities_checked"],lower_sha256=gate.file_digest(path/"lower.json"))
        return True

    def attempt():
        templates=list(centres(anchor,ref,n,goal,d,ancestor))
        scale,heights=templates[1]
        for eps in (Q(1,2048),Q(1,1024),Q(1,512),Q(1,4096),Q(1,256),Q(1,8192),Q(1,16384)):
            law=fit(anchor,n,eps,spectrum,d)
            if not law:
                continue
            _,_,_,low,high=law
            ratios=([max(Z,Q(int(high*10**10),10**10))] if high>=low else [])+[
                    O,Z,Q(1,2),Q(99,100),Q(9,10),Q(19,20)]
            for c in dict.fromkeys(ratios):
                pt=dict(anchor)
                pt.update(heights)
                pt.update(trial(pt,n,law,c,spectrum,d,True))
                if verify(pt,dict(kind="preserved length moments",scale=scale,radius=eps,correlation=c)):
                    return
    attempt()
    conic.write_json(args.output,result)
    print(result["status"],n,args.role,goal,flush=True)


if __name__=="__main__":
    main()
