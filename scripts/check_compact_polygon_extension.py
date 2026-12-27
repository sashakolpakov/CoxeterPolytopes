"""Check whether the recorded edge laws and the joint height constraints are compatible.

All attempts are rational assignments in the frozen input. The four-point
quadrature is an ansatz for a primal observation, never a modelling assumption.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import json
import os
import sys

ROOT=Path(__file__).resolve().parents[1]
O=Q(1)
Z=Q(0)


def read(path):
    return json.loads(path.read_bytes())


def solve(A,b):
    n=len(b)
    a=[list(r)+[v] for r,v in zip(A,b,strict=True)]
    for i in range(n):
        j=next((j for j in range(i,n) if a[j][i]),None)
        if j is None:
            return
        a[i],a[j]=a[j],a[i]
        a[i]=[Q(x)/a[i][i] for x in a[i]]
        for j in range(n):
            if i!=j and a[j][i]:
                r=a[j][i]
                a[j]=[x-r*y for x,y in zip(a[j],a[i],strict=True)]
    x=[r[-1] for r in a]
    assert [sum((u*v for u,v in zip(r,x,strict=True)),Z) for r in A]==b
    return x


def reconstruct(point,n,epsilon,spectrum):
    """Preserve the four moments of 1,t,r,t². Recover the other observed moments."""
    I=range(n)
    label=f"A{n}"
    answer={}
    def term(i,j):
        return point[f"time_product_{label}_{min(i,j)}_{max(i,j)}"]
    def T(i):
        return point[f"T_{label}_{i}"]
    def h(w):
        t=spectrum.time(w)
        return [O,t,spectrum.reverse(w),t*t]
    smallest=O
    for i in I:
        head=f"{label}_{i}"
        m,t,w,y,a=O,T(i),point[f"W_{head}"],point[f"Y_{head}"],term(i,i)
        fit=spectrum.gauss(m,t,w,y)
        if not fit:
            return None
        u,v=fit
        nodes=[u-epsilon,u+epsilon,v-epsilon,v+epsilon]
        if not 0<=nodes[0]<nodes[1]<nodes[2]<nodes[3]<1:
            return None
        weights=solve(list(zip(*(h(g) for g in nodes))),[O,t,1-2*y,a])
        if not weights or min(weights)<0:
            return None
        mass=list(zip(nodes,weights,strict=True))
        def avg(f):
            return sum((c*f(g) for g,c in mass),Z)
        answer["W_"+head]=avg(lambda q:q)
        assert answer["W_"+head]>w
        smallest=min(smallest,answer["W_"+head]-w)
        if f"angle_third_{head}" not in point:
            continue
        answer["angle_third_"+head]=avg(lambda u:u**3/(1+u*u)**2)
        for j in I:
            if i==j:
                continue
            slope=(term(i,j)-t*T(j))/(a-t*t)
            def other(g):
                return T(j)+slope*(spectrum.time(g)-t)
            assert avg(other)==T(j) and avg(lambda q:other(q)*spectrum.time(q))==term(i,j)
            for k in range(3):
                answer[f"neighbour_{head}_{j}_{k}"]=avg(lambda q:other(q)*q**k/(1+q*q)**2)
    assert answer.keys()<=point.keys()
    return answer,smallest


def centres(seed,ref,n,goal,d,ancestor):
    """A constant mean adjusted at all the old heights. Recover all covariances together."""
    I=range(n)
    D="A",n
    C=d.inverse(D)
    G=d.majorant(D)
    tag=f"A{n}"
    X=[ref[f"X_{tag}_{i}"] for i in I]
    values=[d.root(C[i][i])*X[i] for i in I]
    f=[values[i]-(values[i-1] if i else Z)/2-(values[i+1] if i+1<n else Z)/2 for i in I]
    start=sum(f[i]*C[i][j]*f[j] for i in I for j in I)
    top=d.root(goal/start)
    opts=[top,top-Q(1,10000),top-Q(1,1000),top-Q(1,200),top-Q(1,100),Q(21,20),Q(103,100)]
    for scale in opts:
        if not 1<=scale<=top:
            continue
        basic=dict(ref)
        for i in I:
            basic[f"X_{tag}_{i}"]=scale*X[i]
        adjusted=ancestor.vector(basic,n,goal,1,("pair","root","all",Z),d)
        old={k:v for k,v in adjusted.items() if k.startswith(("flow_"+tag+"_",f"X_{tag}_"))}
        coeff=solve(G,[scale*x for x in X])
        for i in I:
            old[f"centre_transverse_{tag}_{i}"]=sum(coeff[j]*seed[f"transverse_{tag}_{i}_{j}"] for j in I if j!=i)
        yield scale,old


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog")
    parser=ArgumentParser()
    parser.add_argument("--dimension",type=int,required=True,choices=[9,10])
    parser.add_argument("--role",choices=["lp","sdp"],required=True)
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
    result=dict(status="EDGE_LAW_EXTENSION_OPEN",model=before,parent=gate.file_digest(seed),
                dimension=n,role=args.role,trials=[],accepted_bounds_changed=False,realization_claimed=False)
    tag=f"A{n}"
    group=(f"flow_{tag}_",f"X_{tag}_",f"centre_transverse_{tag}_",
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
        print(note["kind"],float(note["scale"]),float(note["radius"]),len(bad),[a for a,b in bad[:6]],flush=True)
        if bad:
            return False
        checked=conic.check_point(P,pt)
        assert conic.value(obj,pt)==1-goal and before==gate.file_digest(path/"model.json")
        result.update(status="RATIONAL_OPTIMUM_ATTAINED",point=pt,exact_energy=goal,
                      candidate_sha256=checked["candidate_sha256"],blocks=len(checked["blocks"]),
                      equations=checked["equalities_checked"],lower_sha256=gate.file_digest(path/"lower.json"))
        return True

    def attempt():
        if args.role=="lp":
            keys={f"W_{tag}_{i}" for i in range(n)}
            slopes=[]
            for c in blocks:
                row=c["entries"][0][0]
                z=conic.value(row,anchor)
                if z<0:
                    a=sum((row.get(k,Z) for k in keys),Z)
                    if a<=0:
                        break
                    slopes.append(-z/a)
            else:
                delta=Q((max(slopes or [Z])*(1<<60))//1+1,1<<60)
                proposal=dict(anchor)
                for k in keys:
                    proposal[k]+=delta
                if verify(proposal,dict(kind="shift",scale=O,radius=delta)):
                    return
        templates=list(centres(anchor,ref,n,goal,d,ancestor))
        for eps in (Q(1,128),Q(1,80),Q(1,256),Q(1,64),Q(1,512)):
            proposal=reconstruct(anchor,n,eps,spectrum)
            if proposal is None:
                print("no quadrature",eps,flush=True)
                continue
            data,smallest=proposal
            for scale,heights in templates:
                pt=dict(anchor)
                pt.update(heights)
                pt.update(data)
                if verify(pt,dict(kind="four-point",scale=scale,radius=eps,minimum_change=smallest)):
                    return
    attempt()
    conic.write_json(args.output,result)
    print(result["status"],n,args.role,goal,flush=True)


if __name__=="__main__":
    main()
