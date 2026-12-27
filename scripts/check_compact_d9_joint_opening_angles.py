"""Test every remaining finite opening against one tangent vector and all three alternative last edges."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import os
import sys

from check_compact_common_face_covariance import ROOT,inherited_lock

NOTE="research/global_formulation/compact_d9_joint_opening_angles.md"


def templates(attachment):
    from flint import fmpq_mat
    simple={(i,i+1) for i in range(7)}|{(6,8),(attachment,10)}
    pairs=simple|{(0,9),(1,10)}
    plans=[]
    nodes=range(11)
    def reached(S,start):
        seed=set(start)
        while True:
            new=seed|{j for j in S if any(tuple(sorted((i,j))) in pairs for i in seed)}
            if new==seed:return seed
            seed=new
    for size in range(1,10):
        for S in combinations(nodes,size):
            if 0 in S and 9 in S:continue
            high=1 in S and 10 in S
            if high and set(S).intersection((0,2,attachment)):continue
            normals=[j for j in nodes if j not in S and set(S)<=reached(S,[j])]
            project_p={9,10}.intersection(S)
            use_p=bool(project_p) and set(S)<=reached(S,project_p)
            if not normals and not use_p:continue
            sub=[j for j in S if not high or j not in (1,10)]
            rows=[[int(i==j)-Q(tuple(sorted((i,j))) in simple,2) for j in sub] for i in sub]
            if any(fmpq_mat([[str(u) for u in row[:k]] for row in rows[:k]]).det()<=0 for k in range(1,len(rows)+1)):
                continue
            inv=fmpq_mat([[str(u) for u in row] for row in rows]).inv() if rows else None
            by_input={j:[(i,inv[z,k]) for z,i in enumerate(sub) if inv[z,k]] for k,j in enumerate(sub)}
            plans.append((S,high,by_input,([-1] if use_p else [])+normals))
    return simple,plans


def scalar_data(m,attachment,template):
    from flint import arb,fmpq
    simple,plans=template
    zero=arb(0);one=arb(1);sq2=arb(2).sqrt();phi=(1+arb(5).sqrt())/2
    g=arb.cos_pi_fmpq(fmpq(1,m));sin2=1-g*g
    c=one/(2 if attachment==2 else 4)
    k=(one/(2 if attachment==2 else 8)).sqrt()
    h=(4*(g+c)**2-k*k).sqrt()
    rho=k/(2*(g+c));t2=(1-rho*rho).sqrt();t1=1/(sq2*t2);r1=(1-t1*t1).sqrt()
    V=([g+one/2,g,one]+[zero]*6) if attachment==2 else [g+one/4,g-one/4,3*one/4]+[one/4]*6
    V=[sq2*v for v in V]
    normals=[]
    for i in range(9):
        u=[zero]*9
        if i<7:u[i]=-1/sq2;u[i+1]=1/sq2
        elif i==7:u[7]=u[8]=-1/sq2
        else:u[7]=-1/sq2;u[8]=1/sq2
        normals.append([zero,*u])
    normals.extend([[t1/r1,1/r1,*([zero]*8)],[h,*[V[i]-normals[1][i+1] for i in range(9)]]])
    p=[one,*([zero]*9)]
    def lor(x,y):return -x[0]*y[0]+sum((a*b for a,b in zip(x[1:],y[1:],strict=True)),zero)
    vals={r:one/2 for r in simple}
    vals[0,9]=one/(sq2*r1);vals[1,10]=g
    for i,j in combinations(range(11),2):
        assert abs(lor(normals[i],normals[j])+vals.get((i,j),zero))<arb("1e-40")
    rows=[]
    keys=set()
    def add(name,A,b):
        norm=sum((z*z for z in A),zero).sqrt()
        if not norm>0:return
        A=[z/norm for z in A];b=b/norm
        key=tuple(round(float(z),10) for z in A+[b])
        if key not in keys:
            rows.append((name,A,b));keys.add(key)
    for i,n in enumerate(normals):
        add(f"wall_{i}",[-z for z in n[1:]],-n[0])
        add(f"wall_height_{i}",n[1:],n[0]-arb(21)/50)
    # High-order tube for both individual normals and their positive sum.
    s=(2*(1-g)).sqrt()
    B=(arb(1)/5).sqrt()
    if m>6:B=min(B,phi*sin2.sqrt(),key=float)
    add("ridge_sum",V,h-B*s)
    for j in (1,10):add(f"ridge_wall_{j}",normals[j][1:],normals[j][0]-B*sin2.sqrt())
    d=[]
    for i in range(9):
        if i<7:d.append([one/arb(i+1).sqrt() if j<=i else zero for j in range(9)])
        else:d.append([one/3]*8+[(one if i==7 else -one)/3])
    add("first_wall_cap",[-x for x in d[0]],-t1)
    add("first_edge",d[0],t1/(1+r1))
    add("second_edge",d[1],t2/(1+rho))
    for i in range(2,9):
        r=1/arb(i+1).sqrt() if i<7 else one/3
        t=((1+r*r/phi)/phi).sqrt()
        add(f"retained_edge_{i}",d[i],t/(1+(1-t*t).sqrt()))
    coeff=(1-t1*t1)/t1
    add("fourth_face_point",[t1,coeff,*([zero]*7)],1-(1-t1*t1-coeff*coeff).sqrt())
    attempted=0
    for S,high,inv,inits in plans:
        for j in inits:
            original=p if j==-1 else normals[j]
            inputs={i:(normals[i][0] if j==-1 else vals.get(tuple(sorted((i,j))),zero)) for i in S}
            weights={i:zero for i in S}
            for i,z in inputs.items():
                if z==0:continue
                for k,v in inv.get(i,[]):weights[k]+=z*v
            if high:
                z,w=inputs[1],inputs[10]
                weights[1]=(z+g*w)/sin2;weights[10]=(w+g*z)/sin2
            norm2=sum((weights[i]*inputs[i] for i in S),zero)+(1 if j==-1 else -1)
            if not norm2>0:continue
            nz=[(i,z) for i,z in weights.items() if not z==0]
            Y=[original[k]+sum((z*normals[i][k] for i,z in nz),zero) for k in range(10)]
            assert Y[0]>0
            attempted+=1
            add(f"projection_{j}_"+"_".join(map(str,S)),Y[1:],Y[0]-norm2.sqrt())
    thresholds=[arb(6).sqrt()/(arb(7).sqrt()+1),arb(7).sqrt()/(3+sq2)]
    return rows,[(6,d[6],thresholds[0]),(7,d[7],thresholds[1]),(8,d[8],thresholds[1])],attempted


def certify(rows):
    import numpy as np
    from scipy.optimize import minimize,nnls
    from flint import arb,fmpq
    from check_compact_shared_wall_laws import rational_floor
    A=np.array([[float(z) for z in u] for _,u,_ in rows])
    b=np.array([float(v) for _,_,v in rows])
    fit=minimize(lambda x:float(x@x)/2,np.zeros(9),jac=lambda x:x,
            constraints=[dict(type="ineq",fun=lambda x:A@x-b,jac=lambda x:A)],
            method="SLSQP",options={"maxiter":90,"ftol":1e-12})
    x=fit.x
    slacks=A@x-b
    if slacks.min()>-1e-6 and x@x<1-1e-7:
        return dict(excluded=False,approximate_minimum_norm=float(np.linalg.norm(x)))
    # Only verified exact conic multipliers contribute an exclusion.
    for tol in (1e-7,1e-5,1e-3):
        ids=np.flatnonzero(slacks<tol)
        if not len(ids):continue
        try:mult,_=nnls(A[ids].T,x,maxiter=10*len(ids)+100)
        except (ValueError,RuntimeError):continue
        lam={int(i):int(round(v*10**12)) for i,v in zip(ids,mult,strict=True) if v>1e-11}
        if not lam:continue
        rhs=sum((fmpq(v,10**12)*rows[i][2] for i,v in lam.items()),arb(0))
        u=[sum((fmpq(v,10**12)*rows[i][1][j] for i,v in lam.items()),arb(0)) for j in range(9)]
        gap=rhs-sum((z*z for z in u),arb(0)).sqrt()
        if gap>arb("1e-12"):
            return dict(excluded=True,lower_gap=rational_floor(gap),multipliers={rows[i][0]:Q(v,10**12) for i,v in lam.items()})
    return dict(excluded=False,approximate_minimum_norm=float(np.linalg.norm(x)))


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from flint import ctx
    from research.global_formulation import conic,solver_gate as gate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    assert out.parent==ROOT/"results" and not out.exists()
    ctx.prec=192
    record={}
    for name,attachment,bound in (("long",2,95),("fork",7,70)):
        template=templates(attachment);tab={}
        for m in range(4,bound+1):
            if m==6:continue
            rows,options,trials=scalar_data(m,attachment,template)
            choices={str(i):certify([*rows,(f"required_large_axis_{i}",u,v)]) for i,u,v in options}
            tab[str(m)]=dict(projection_trials=trials,distinct_constraints=len(rows),branches=choices,
                     excluded=all(item["excluded"] for item in choices.values()))
        record[name]=tab
        print(name,"all three branches excluded",[m for m,r in tab.items() if r["excluded"]],flush=True)
    files=[Path(__file__).resolve(),ROOT/NOTE,ROOT/"scripts/check_compact_shared_wall_laws.py",
         *[ROOT/"research/global_formulation"/(n+".md") for n in ("compact_d9_second_bond_gap",
            "compact_d9_third_edge_cap","compact_d9_compulsory_face_probe","compact_d9_retained","compact_d9_unbounded_length")]]
    conic.write_json(out,dict(status="EXACT_D9_FINITE_JOINT_ANGULAR_EXCLUSIONS",record=record,
        source_sha256={str(p.relative_to(ROOT)):gate.file_digest(p) for p in files},
        all_positive_exclusions_have_exact_duals=True,accepted_bounds_changed=False))


if __name__=="__main__":
    main()
