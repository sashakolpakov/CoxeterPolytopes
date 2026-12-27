"""Test the actual D9 opening support of all 52 axial atoms and price degree-two constraints."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
import json
import sys

from flint import arb, ctx, fmpq, fmpq_mat
from check_compact_shared_wall_prism_edges import ROOT, ball, outside, shape, ray_floor, upper_form, inherited_lock, compact_distances, conic, gate

sys.path.insert(0,str(ROOT))
from research.global_formulation.compact_nine_traces import trace_forms

ATOMS=ROOT/"results/compact_divisor_radial_supported_covariances_20261226.json"
PARENT=ROOT/"results/compact_distance_20261223/n9/prismMarkedProducts1sdp/reducedTime1"
N=9


def unit(i):
    return [Q(i==k) for k in range(N)]


def plus(a,b,scale=1):
    return [x+scale*y for x,y in zip(a,b,strict=True)]


def factors(C):
    phi=(1+arb(5).sqrt())/2
    beta=Q(79,128)
    arc2=ball(2).sqrt()
    out={}
    for i in range(N):
        out[f"height_sign_{i}"]=(0,unit(i))
        rho=C[0][i]**2/(C[0][0]*C[i][i])
        s=arb(1)/2 if i==0 else (1+ball(rho)/phi)/phi
        if i==1:
            # The pure cap and acuteness give the stronger unconditional second time.
            assert ball(1/(2*beta))>s
            s=ball(1/(2*beta))
        half=s.sqrt()/(1+(1-s).sqrt())
        out[f"half_edge_{i}"]=(-outside(ball(C[i][i]).sqrt()*half),C[i])
    out["first_cap"]=(outside((ball(C[0][0])*ball(beta)).sqrt(),True),[-x for x in C[0]])
    out["second_normal_height"]=(Q(21,50),[-x for x in unit(1)])
    turn=(2*ball(beta)).sqrt()-(2*(1-ball(beta))*(2*ball(beta)-1)).sqrt()
    out["turn_to_fourth_point"]=(-outside(turn),plus(C[0],unit(0),-2*(1-beta)))
    # Radical-free upper tangent to the shell in each coordinate. These are redundant at an actual atom.
    for i in range(N):
        out[f"height_cap_{i}"]=(outside(1/ball(C[i][i]).sqrt(),True),[-x for x in unit(i)])
    return out


def conditional_factors(C):
    D6=compact_distances.inverse(("D",6))
    steps=[ray_floor(D6,i) for i in range(6)]
    result={}
    for m in (4,5):
        pts,t,h,g=shape(m,steps)
        extra={}
        for key,(T,X) in pts.items():
            if key!="p":
                extra[key]=(-outside(T-1),upper_form(C[0],X))
        extra["known_first_cap"]=(outside(arb(2).sqrt()*t,True),[-x for x in C[0]])
        coeff=[ball(C[1][i])*g+ball(C[2][i])/2 for i in range(N)]
        extra["shared_wall_contains_remote"]=(outside(h,True),[-outside(x) for x in coeff])
        result[m]=extra
    return result


def rat(x):
    return fmpq(str(x))


def q(x):
    return Q(int(x.numerator),int(x.denominator))


def price(atoms, w, raw, base, extra, C):
    augmented=fmpq_mat([[1,*map(rat,v)] for v in atoms])
    WW=fmpq_mat([[rat(w[i])*augmented[i,j] for j in range(10)] for i in range(len(atoms))])
    M=augmented.transpose()*WW
    for i in range(N):
        assert q(M[0,i+1])==Q(raw[f"flow_D9_height_{i}"])
        for j in range(i,N):
            assert q(M[i+1,j+1])==Q(raw[f"flow_D9_square_{i}_{j}"])
    def probe(facs, cutoff=None):
        names=list(facs)
        L=fmpq_mat([[rat(b),*map(rat,v)] for b,v in facs.values()])
        Z=augmented*L.transpose()
        good=[i for i in range(len(atoms)) if all(Z[i,j]>=0 for j in range(len(names)))]
        bad={name:sum(w[i] for i in range(len(atoms)) if Z[i,j]<0) for j,name in enumerate(names)}
        return good,{k:v for k,v in bad.items() if v}
    good,viol=probe(base)
    caps={"unconditional":dict(admitted_atoms=len(good),indices=good,admitted_mass=sum(w[i] for i in good),row_violations=viol)}
    for m,ex in extra.items():
        ok,bad=probe(dict(base,**ex))
        cap=sum(w[i] for i in ok)
        old=Q(raw[f"shared_wall_D9_6_label{m}_mass"])
        cap_test={}
        if old and cap>=old:
            for i,v in enumerate(C):
                scores=[sum(a*b for a,b in zip(v,atom)) for atom in atoms]
                # The target heights of the union coincide with the active label when the other has mass zero.
                if Q(raw[f"shared_wall_D9_6_label{9-m}_mass"])!=0:
                    continue
                target=sum(a*Q(raw[f"flow_D9_wall_6_0_height_{j}"]) for j,a in enumerate(v))
                def extreme(rev):
                    left=old
                    total=Q(0)
                    for k in sorted(ok,key=lambda k:scores[k],reverse=rev):
                        take=min(w[k],left);left-=take;total+=scores[k]*take
                        if not left:break
                    assert left==0
                    return total
                lo,hi=extreme(False),extreme(True)
                cap_test[i]=dict(low=lo,target=target,high=hi,passes=lo<=target<=hi)
        caps[m]=dict(admitted_atoms=len(ok),indices=ok,admitted_mass=cap,required_mass=old,
                     row_violations=bad,conditional_height_capacity=cap_test)
    return M,caps


def support_extrema(C, base, all_dirs):
    """SOCP dual feasible prices. Numerical optimization only proposes nonnegative multipliers."""
    import numpy as np
    from scipy.optimize import minimize
    from research.global_formulation.compact_diameter_pair import metric
    A=metric("D9")
    LO=[Q(b) for b,_ in base.values()]
    B=[v for _,v in base.values()]
    af=np.asarray(A,dtype=float);lf=np.array(LO,dtype=float);bf=np.array(B,dtype=float)
    def upper(n):
        nf=np.asarray(n,dtype=float)
        def compute(x):
            z=nf+x@bf
            z2=float(z@af@z)
            t=max(z2,1e-18)**.5
            return t+lf@x,lf+bf@(af@z)/t
        champ=minimize(compute,np.zeros(len(LO)),jac=True,method="L-BFGS-B",
                       bounds=[(0,None)]*len(LO),options={"maxiter":200,"ftol":1.e-13,"gtol":1.e-9})
        vals=[Q(max(0,round(float(v)*10**9)),10**9) for v in champ.x]
        z=[n[i]+sum(v*row[i] for v,row in zip(vals,B)) for i in range(N)]
        sq=sum(z[i]*A[i][j]*z[j] for i in range(N) for j in range(N))
        assert sq>=0 and min(vals)>=0
        bound=(Q(0) if sq==0 else outside(ball(sq).sqrt(),True))+sum(v*b for v,b in zip(vals,LO))
        return bound,{k:v for k,v in zip(base,vals) if v}
    out=dict(base)
    cert={}
    for key,v in all_dirs.items():
        for sign in (1,-1):
            n=[s*sign for s in v]
            u,lam=upper(n)
            name=f"dual_upper_{key}_{sign}"
            out[name]=(u,[-t for t in n])
            cert[name]=dict(upper=u,linear_direction=n,nonnegative_multipliers=lam)
    return out,cert


def products(C, M, forms):
    names=list(forms)
    L=fmpq_mat([[rat(b),*map(rat,v)] for b,v in forms.values()])
    H=L*M
    Z=H*L.transpose()
    negative=[]
    for i,j in combinations_with_replacement(range(len(names)),2):
        if Z[i,j]<0:
            negative.append((q(Z[i,j]),names[i],names[j]))
    weighted=[]
    for i,k in enumerate(names):
        y=[q(H[i,j]) for j in range(1,N+1)]
        # For every actual endpoint |F|<=1, so ||E[L F]||<=E[L].
        a=q(H[i,0])
        z=a*a-sum(y[j]*C[j][l]*y[l] for j in range(N) for l in range(N))
        if z<0 or a<0:
            weighted.append((z,k,a))
    negative.sort()
    return dict(factors=len(forms),pairs=len(names)*(len(names)+1)//2,negative_products=len(negative),
                worst_five_products=negative[:5],negative_weighted_norms=weighted)


def main():
    inherited_lock()
    ctx.prec=256
    sys.set_int_max_str_digits(300000)
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    out=(ROOT/a.out).resolve()
    assert __debug__ and not out.exists() and out.is_relative_to(ROOT/"results")
    C=trace_forms()[2]["D9"]
    rec=json.loads(ATOMS.read_bytes())
    chosen,=[c for c in rec["candidates"] if c["label"]=="heights_max_repaired"]
    pts=[[Q(x) for x in row] for row in chosen["points"]]
    w=list(map(Q,chosen["weights"]))
    assert len(pts)==len(w)==52 and min(w)>0 and sum(w)==1
    raw=json.loads((PARENT/"original_point.exact.json").read_bytes())
    rc=json.loads((PARENT/"result.json").read_bytes())
    assert rc["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    base=factors(C)
    M,caps=price(pts,w,raw,base,conditional_factors(C),C)
    import numpy as np
    hmat=np.asarray([[float(M[i+1,j+1]-M[0,i+1]*M[0,j+1]) for j in range(N)] for i in range(N)])
    _,vecs=np.linalg.eigh(hmat)
    dirs={**{f"height{i}":unit(i) for i in range(N)},**{f"axial{i}":C[i] for i in range(N)},
          **{f"cov_direction{j}":[Q(round(float(x)*10**5),10**5) for x in vecs[:,j]] for j in range(N)}}
    all_forms,cert=support_extrema(C,base,dirs)
    result=products(C,M,all_forms)
    sources=[ATOMS,PARENT/"result.json",PARENT/"original_point.exact.json",Path(__file__),
             ROOT/"scripts/check_compact_shared_wall_prism_edges.py",ROOT/"research/global_formulation/compact_d9_axial_atom_support.md",
             ROOT/"research/global_formulation/compact_d9_opening_rows.md",ROOT/"research/global_formulation/compact_d9_retained.md",
             ROOT/"research/global_formulation/compact_d9_compulsory_face_probe.md",ROOT/"research/global_formulation/compact_shared_wall_prism_edges.md"]
    conic.write_json(out,dict(status="EXACT_D9_AXIAL_ATOM_AND_DEGREE_TWO_SUPPORT_PRICING",
        parent_point_sha256=rc["point_sha256"],atom_checks=caps,base_factors=base,certified_linear_bounds=cert,
        moment_pricing=result,accepted_bounds_changed=False,source_sha256={str(z.resolve().relative_to(ROOT)):gate.file_digest(z) for z in sources}))
    print("52 atoms: uncond and label4 mass",float(caps["unconditional"]["admitted_mass"]),float(caps[4]["admitted_mass"]),
          "required",float(caps[4]["required_mass"]),"products/norm failures",result["negative_products"],len(result["negative_weighted_norms"]),flush=True)


if __name__=="__main__":
    main()
