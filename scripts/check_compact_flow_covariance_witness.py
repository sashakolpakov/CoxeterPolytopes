"""Try a direct common-moment extension of the inherited rational chain point.

No solver or added model. Report a global witness only on exact full replay.
"""
import os
import json
from pathlib import Path
from argparse import ArgumentParser
from fractions import Fraction as Q
import sys

ROOT=Path(__file__).resolve().parents[1]


def read(p):
    return json.loads(p.read_bytes())


def vector(base,n,goal,flag,rule,d):
    pt=dict(base)
    I=range(n)
    tag=f"flow_A{n}_"
    name=f"A{n}"
    for key in (f"E_{name}",f"cost_none_{name}","slot_0_0_2"):
        assert pt[key]==1
        pt[key]=goal
    C=d.inverse(("A",n))
    M=[d.root(C[i][i])*pt[f"X_{name}_{i}"] for i in I]
    f=[M[i]-(M[i-1] if i else Q(0))/2-(M[i+1] if i+1<n else Q(0))/2 for i in I]
    # Avoid floating zeros at the two chain ends.
    f=list(map(Q,f))
    e=sum(f[i]*C[i][j]*f[j] for i in I for j in I)
    assert 0<e<=goal and min(f)>=0
    pt[tag+"mass"]=Q(1)
    pt[tag+"energy"]=goal
    trial=rule
    if trial[0]=="pair":
        _,metric,dist,diagonal=trial
        dvec=[d.root(C[i][i]) for i in I]
        cvec=[Q(v) for v in (
            [Q(1)]*n if metric=="flat" else
            dvec if metric=="root" else
            [1/x for x in dvec] if metric=="inverse" else
            [C[i][i] for i in I] if metric=="square" else
            [M[i] for i in I])]
        S=[[Q(0)]*n for i in I]
        for i in I:
            for j in range(i):
                factor=Q(1)
                if dist=="near":
                    factor=Q(1,i-j)
                elif dist=="far":
                    factor=Q(i-j,n-1)
                elif dist=="mirror":
                    factor=Q(1,1+abs(i+j-n+1))
                elif dist=="halves":
                    factor=Q(int(2*i>=n and 2*j<n))
                elif dist=="opposite":
                    factor=Q(int(i+j==n-1))
                elif dist=="pairs":
                    factor=Q(int(i-j<=2))
                elif dist=="tilted":
                    factor=Q(1)-d.root(C[i][j]**2/(C[i][i]*C[j][j]))
                a=factor*f[i]*f[j]
                S[i][i]+=a*cvec[j]/cvec[i]
                S[j][j]+=a*cvec[i]/cvec[j]
                S[i][j]=S[j][i]=-a
        normal=sum(S[i][j]*C[i][j] for i in I for j in I)
        assert normal>0
        for i in I:
            for j in I:
                a=S[i][j]/normal
                add=Q(int(i==j))*f[i]*M[i]/(e*C[i][i])
                S[i][j]=(1-diagonal)*a+diagonal*add
        assert sum(S[i][j]*C[i][j] for i in I for j in I)==1
    if rule=="ray":
        w=f
    elif rule=="middle":
        w=[Q(i in ((n-1)//2,n//2)) for i in I]
    else:
        w=[Q(1)]*n
    norm=sum(w[i]*C[i][j]*w[j] for i in I for j in I)
    for i in I:
        pt[tag+f"height_{i}"]=f[i]
        pt[tag+f"time_{i}"]=pt[f"T_{name}_{i}"]
        for j in range(i+1):
            if trial[0]=="pair":
                delta=S[i][j]
            elif rule=="diag":
                delta=Q(int(i==j))*f[i]*M[i]/(e*C[i][i])
            elif rule=="diagu":
                delta=Q(int(i==j),n)/C[i][i]
            else:
                delta=w[i]*w[j]/norm
            pt[tag+f"square_{j}_{i}"]=f[i]*f[j]+(goal-e)*delta
        kind=(int(min(i,n-1-i)<flag[0])^flag[1]) if isinstance(flag,tuple) else flag
        prefix=tag+f"wall_{1<<i}_{kind}_"
        if prefix+"mass" not in pt:
            return None
        pt[prefix+"mass"]=Q(1)
        for j in I:
            pt[prefix+f"height_{j}"]=f[j]
    assert pt.keys()==base.keys()
    return pt


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--dimension",type=int,required=True,choices=(9,10))
    parser.add_argument("--model",required=True,choices=("flow1lp","flow1sdp","trans1lp","trans1sdp"))
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_distances as d
    from research.global_formulation.compact_distance_coupling import verify_lower
    n=args.dimension
    path=ROOT/"results"/"compact_distance_20261223"/f"n{n}"/args.model
    assert not args.output.exists()
    model_hash=gate.file_digest(path/"model.json")
    gate.check_registered_input(model_hash,path/"registration"/"result.json")
    P=conic.read_model(path/"model.json")
    lower=read(path/"lower.json")
    verify_lower(P,n,lower)
    goal=Q(lower["bound"])
    obj={k:Q(x) for k,x in read(path/"objective.json").items()}
    base={k:Q(x) for k,x in read(path/"reference.json").items()}
    conic.check_point(P,base)
    subset={f"E_A{n}",f"cost_none_A{n}","slot_0_0_2"}
    def changed(row):
        return any(x.startswith(f"flow_A{n}_") or x in subset for x in row)
    equations=[r for r in P["equations"] if changed(r)]
    blocks=[b for b in P["blocks"] if any(changed(e) for r in b["entries"] for e in r)]
    print("Affecting",len(equations),len(blocks),float(goal),flush=True)
    tests=[]
    result=dict(status="UNSUCCESSFUL_TRIALS",dimension=n,model=model_hash,tests=tests,
                accepted_bounds_changed=False,geometric_feasibility_claimed=False)
    smallest=100000
    trials=[("pair",a,k,b) for b in (Q(0),Q(1,8),Q(1,4),Q(1,2))
            for k in ("all","tilted","near","far","mirror","opposite","halves","pairs")
            for a in ("root","flat","square","Xroot","inverse")]
    cache=None
    # The only varying coordinates at fixed opening flags are the entries
    # of the second moment matrix. Cache exact affine rows in those entries.
    def prepare_rows(flag):
        nonlocal cache
        seed=vector(base,n,goal,flag,trials[0],d)
        if seed is None:
            return None
        key=f"flow_A{n}_square_"
        if any(conic.value(r,seed) for r in equations):
            return None
        assert all(not any(k.startswith(key) for k in r) for r in equations)
        if cache is None:
            cache=[b for b in blocks if len(b["entries"])==1]
        rows=[]
        for b in cache:
            row=b["entries"][0][0]
            coeff={k:q for k,q in row.items() if k.startswith(key)}
            v=conic.value(row,seed)
            if not coeff and v<0:
                return None
            if not coeff:
                continue
            v-=conic.value(coeff,seed)
            rows.append((b["name"],v,coeff))
        return rows
    for flag in (1,0,*[(i,g) for i in range(1,(n+1)//2) for g in (0,1)]):
        rows=prepare_rows(flag)
        if rows is None:
            print("No mean with",flag,flush=True)
            continue
        import numpy as np
        order=sorted(set(k for _,_,r in rows for k in r))
        M=np.array([[float(r.get(k,0)) for k in order] for _,_,r in rows])
        V=np.array([float(v) for _,v,_ in rows])
        for trial in trials:
            pt=vector(base,n,goal,flag,trial,d)
            slack=V+M@np.array([float(pt[k]) for k in order])
            proposals=int(np.count_nonzero(slack < -1e-8))
            # A numerical hint only shortlists explicit points for verification.
            if proposals>=smallest and proposals:
                continue
            if not pt:
                continue
            assert 1-conic.value(obj,pt)==goal
            bad=[("equation",float(conic.value(r,pt))) for r in equations if conic.value(r,pt)]
            for block in blocks:
                matrix=[[conic.value(item,pt) for item in row] for row in block["entries"]]
                try:
                    conic.psd_pivots(matrix)
                except ValueError:
                    bad.append((block["name"],float(matrix[0][0]) if len(matrix)==1 else None))
            smallest=min(smallest,len(bad))
            tests.append(dict(flag=flag,trial=trial,violations=bad[:40],count=len(bad)))
            print(flag,trial,len(bad),bad[:3],flush=True)
            if bad:
                continue
            check=conic.check_point(P,pt)
            result.update(status="RATIONAL_OPTIMUM_ATTAINED",point=pt,exact_energy=goal,
                candidate_sha256=check["candidate_sha256"],blocks=len(check["blocks"]),
                equations=check["equalities_checked"],lower_sha256=gate.file_digest(path/"lower.json"))
            assert model_hash==gate.file_digest(path/"model.json")
            conic.write_json(args.output,result)
            print(result["status"],args.model,n,goal,flush=True)
            return
    conic.write_json(args.output,result)


if __name__=="__main__":
    main()
