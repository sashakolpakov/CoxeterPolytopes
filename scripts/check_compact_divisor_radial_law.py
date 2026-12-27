"""Search for and verify exact positive endpoint laws on the diameter sphere."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys
from time import monotonic

from flint import fmpq_mat
from check_compact_diameter_interior_edge_probes import build_forms, rational
from solve_compact_distance_lp import ROOT, inherited_lock


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mv(A, x):
    return [dot(row, x) for row in A]


def upper(n):
    return [(i, j) for i in range(n) for j in range(i, n)]


def scaled_integers(x, np):
    v = np.asarray(x)
    m = np.max(np.abs(v))
    return [int(k) for k in np.rint(v/m*10**7)]


def exact_fit(columns, target, shortlist, np):
    from scipy.linalg import qr
    if not shortlist or len(shortlist)>len(target):
        return None
    cc = [columns(i) for i in shortlist]
    n = len(cc)
    mat = np.asarray(cc, dtype=float)
    _, _, perm = qr(mat, pivoting=True, mode="economic")
    rows = list(perm[:n])
    try:
        square = fmpq_mat([[rational(Q(c[i])) for c in cc] for i in rows])
        b = fmpq_mat([[rational(Q(target[i]))] for i in rows])
        sol = square.solve(b)
    except (ValueError, ZeroDivisionError):
        return None
    weights = [Q(str(sol[i, 0])) for i in range(n)]
    if min(weights)<=0:
        return None
    if any(dot(weights, [c[i] for c in cc])!=t for i,t in enumerate(target)):
        return None
    return weights


def numeric_fit(cols, target, np):
    from scipy.optimize import nnls
    A = np.asarray(cols).T
    if A.shape[1] < A.shape[0]:
        return [], None
    scale = np.maximum(np.maximum(np.max(np.abs(A), axis=1), np.abs(target)), 1.e-10)
    B = A/scale[:,None]
    try:
        w, residual = nnls(B, np.asarray(target)/scale, maxiter=4000)
    except (RuntimeError, ValueError):
        return [], None
    return np.flatnonzero(w>1.e-10).tolist(), float(residual)


def rational_sphere_base(C, E):
    from sympy.solvers.diophantine.diophantine import sum_of_four_squares
    # The simple roots e_i-e_{i+1} (i<8) and e_7+e_8 have Gram 2A.
    # Consequently f_i=(b_i.u)/2 gives f' C f = u.u/2.
    a = 2*E
    scale = a.denominator
    four = sum_of_four_squares(a.numerator*scale)
    u = [Q(int(z),scale) for z in four]+[Q(0)]*5
    p = [(u[i]-u[i+1])/2 for i in range(8)]+[(u[7]+u[8])/2]
    assert dot(p,mv(C,p))==E
    return p


def scope_search(h, H, C, E, rows, deadline, np, rng):
    n=len(h); ij=upper(n)
    S=[[H[i][j]-h[i]*h[j] for j in range(n)] for i in range(n)]
    Ch=mv(C,h);d=E-dot(h,Ch)
    assert d>0 and d==sum(C[i][j]*S[i][j] for i in range(n) for j in range(n))
    ns=np.array(S,dtype=float);nh=np.array(h,dtype=float);nc=np.array(C,dtype=float)
    eig,ev=np.linalg.eigh(ns);assert min(eig)>0
    L=ev*np.sqrt(eig)
    means=[constant+dot(a,h) for constant,a in rows.values()]
    assert min(means)>0
    gradients=[a for constant,a in rows.values()]
    ng=np.array(gradients,dtype=float);nm=np.array(means,dtype=float)
    normal=ng/nm[:,None]
    ni=np.array([q[0] for q in ij]);nj=np.array([q[1] for q in ij])
    stats={};sphere_base=rational_sphere_base(C,E)
    np_base=np.array(sphere_base,dtype=float)
    def direct_from(direction):
        cp=mv(C,direction)
        t=-2*dot(sphere_base,cp)/dot(direction,cp)
        return [a+t*v for a,v in zip(sphere_base,direction)]
    def valid_chord(direction):
        cp=mv(C,direction);q=dot(direction,cp);b=dot(h,cp)
        return q and all(q*m*m-2*m*dot(a,direction)*b-d*dot(a,direction)**2>=0
                         for m,a in zip(means,gradients))
    def valid_atom(x):
        return dot(x,mv(C,x))==E and all(c+dot(a,x)>=0 for c,a in rows.values())
    def test(kind, data):
        original=( [S[i][j] for i,j in ij] if kind=="chords" else
                   [Q(1),*h,*[H[i][j] for i,j in ij]] )
        target=np.asarray(original,dtype=float)
        x=np.asarray(data)
        if kind=="chords":
            tile=x[:,ni]*x[:,nj]
        else:
            tile=np.column_stack((np.ones(len(x)),x,x[:,ni]*x[:,nj]))
        # The sphere equality removes one coordinate without reducing the
        # exact validation, which always checks all moment coordinates.
        keep=list(range(len(target)-(kind=="atoms")))
        choice,gap=numeric_fit(tile[:,keep],target[keep],np)
        info=stats.setdefault(kind,{"tested_designs":0,"best_scaled_residual":None})
        info["tested_designs"]+=1
        if gap is not None and (info["best_scaled_residual"] is None or gap<info["best_scaled_residual"]):
            info["best_scaled_residual"]=gap
        if gap is None or gap>3.e-7:return None
        points=[]
        for k in choice:
            if kind=="chords":
                v=scaled_integers(x[k],np)
                if not valid_chord(v):return None
            else:
                v=direct_from(scaled_integers(x[k]-np_base,np))
                if not valid_atom(v):return None
            points.append(v)
        cols=[[v[i]*v[j] for i,j in ij] for v in points]
        if kind=="atoms":cols=[[Q(1),*v,*col] for v,col in zip(points,cols)]
        # Scale the proposed rational columns for the numerical row selection.
        # Exact equality and positivity are mandatory after basis selection.
        weights=exact_fit(cols.__getitem__,original,list(range(len(cols))),np)
        if weights is None:return None
        if kind=="chords":
            assert sum(w*dot(v,mv(C,v))/d for w,v in zip(weights,points))==1
        else:
            assert sum(weights)==1
        return dict(mode=kind,positive_terms=len(weights),witness=list(zip(weights,points)),statistics=stats,
                    slacks=list(rows),deficit=d)
    accepted=[];atoms=[];timer=monotonic()
    floor = float(Q(1,70)) if "floor_70_0" in rows else 0.
    for it in range(55):
        if monotonic()>deadline:break
        N=2400
        # Draw points throughout the positive orthant of the ellipsoid.
        # Vary coordinate scales and Dirichlet shapes to reach both the
        # spherical simplex interior and neighbourhoods of its many faces.
        a=(.09,.19,.4,.8,1.4,3.,6.,12.)[it%8]
        raw=rng.gamma(a,1.,size=(N,n))
        if it%3:raw*=nh
        raw+=.000001*nh
        qraw=np.einsum("bi,ij,bj->b",raw,nc,raw)
        if floor:
            anchor=np.full(n,floor)
            braw=raw@(nc@anchor)
            step=(float(E)-anchor@nc@anchor)/(braw+np.sqrt(braw*braw+qraw*(float(E)-anchor@nc@anchor)))
            pts=anchor+step[:,None]*raw
        else:
            pts=raw*np.sqrt(float(E)/qraw)[:,None]
        ok=np.min((pts-nh)@normal.T+1.,axis=1)>2.e-5
        new=pts[ok]
        if len(new):atoms.extend(new[rng.choice(len(new),min(180,len(new)),replace=False)])
        # Use the covariance ellipsoid, sampled sphere points, and the
        # normalized differences of pairs of such points to propose chords.
        z=rng.normal(size=(2*N,n))@L.T
        directions=np.vstack((z,pts-nh,pts-pts[rng.permutation(len(pts))]))
        directions=directions[np.linalg.norm(directions,axis=1)>1.e-10]
        directions/=np.linalg.norm(directions,axis=1)[:,None]
        q=np.einsum("bi,ij,bj->b",directions,nc,directions)
        b=directions@np.asarray(Ch,dtype=float)
        t=directions@normal.T
        scores=(q[:,None]-2*t*b[:,None]-float(d)*t*t)/q[:,None]
        good=directions[np.min(scores,axis=1)>2.e-5]
        if len(good):accepted.extend(good[rng.choice(len(good),min(170,len(good)),replace=False)])
        if it in (1,3,7,13,21,34,54) or monotonic()>deadline-1.5:
            for kind,pool in (("chords",accepted),("atoms",atoms)):
                if len(pool)<len(ij)+n+1:continue
                ids=rng.choice(len(pool),min(len(pool),2200),replace=False)
                found=test(kind,[pool[j] for j in ids])
                if found:return found
        if monotonic()>timer+8:
            print("sphere",it,len(accepted),len(atoms),stats,flush=True);timer=monotonic()
    return dict(mode="unresolved",statistics=stats,accepted_chords=len(accepted),sampled_atoms=len(atoms),
                slacks=list(rows))


def verify_two_frame_joint(M, pos, h, H, A, E, r):
    """Recover every stored second moment by independent radial draws and residual frame rotations."""
    n=len(h)
    residual=[[A[i][j]-H[i][j]/E for j in range(n)] for i in range(n)]
    names=[("one",),("r",),*[("f",i) for i in range(n)],*[("g",i) for i in range(n)],
           *[("z",i,j) for i in range(n) for j in range(n)]]
    def mean(x):
        if x[0]=="one":return Q(1)
        if x[0]=="r":return r
        if x[0]=="z":return h[x[1]]*h[x[2]]/E
        return h[x[1]]
    def second(a,b):
        if a[0] in ("one","r") or b[0] in ("one","r"):return mean(a)*mean(b)
        if a[0]!="z" and b[0]!="z":
            return H[a[1]][b[1]] if a[0]==b[0] else mean(a)*mean(b)
        if a[0]!="z":return second(b,a)
        i,j=a[1:]
        if b[0]=="f":return H[i][b[1]]*h[j]/E
        if b[0]=="g":return h[i]*H[j][b[1]]/E
        k,l=b[1:]
        return H[i][k]*H[j][l]/(E*E)+r*r*residual[i][k]*residual[j][l]/(n-1)
    for i,a in enumerate(names):
        for j,b in enumerate(names):
            assert M[pos(i,j)]==second(a,b)
    return len(names)**2


def main():
    inherited_lock()
    p=ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=75)
    p.add_argument("--floor-70",action="store_true",help="Also test all 22 factors with every height at least 1/70.")
    args=p.parse_args();out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):raise ValueError("Use a fresh result file")
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(200000)
    import numpy as np
    from research.global_formulation import conic,compact_diameter_pair as pair,compact_nine_traces as traces,solver_gate as gate
    root=ROOT/"results/compact_distance_20261223/n9/jointOrthant1sdp"
    reg=gate.file_digest(root/"model.json");gate.check_registered_input(reg,root/"registration/result.json")
    raw=json.loads((root/"primal1/original_point.exact.json").read_bytes());ph=conic.digest_bytes(conic.canonical(raw))
    prior=json.loads((root/"literal1/result.json").read_bytes())
    assert (reg,ph,prior["status"])==(prior["model_sha256"],prior["point_sha256"],"EXACT_FULL_ORIGINAL_H9_SDP_PRIMAL_REPLAY")
    x={k:Q(v) for k,v in raw.items()};cs=traces.trace_forms()[2];active=None;zero=[];active_pos=None
    for l,r in combinations_with_replacement(pair.TYPES,2):
        tag="diameter_"+(l+"_"+r).replace(":","_")
        idx=pair.cell(tag,pair.metric(l),cs[l],pair.metric(r),cs[r],l==r,(l,r))["coord"]
        M=[[x[idx(i,j)] for j in range(20)] for i in range(20)]
        if M[0][0]==0:
            assert all(not y for row in M for y in row);zero.append(tag);continue
        assert active is None and (l,r)==("D9","D9") and M[0][0]==1;active=M;active_pos=idx
    M=active;r=M[0][1];C=cs["D9"];h=M[0][2:11];H=[row[2:11] for row in M[2:11]]
    assert all(M[1][j]==r*M[0][j] for j in range(20))
    for i in range(9):
        assert M[0][11+i]==h[i]
        for j in range(9):assert M[11+i][11+j]==H[i][j] and M[2+i][11+j]==h[i]*h[j]
    E=1-r*r;assert E==sum(C[i][j]*H[i][j] for i in range(9) for j in range(9))
    forms,_=build_forms(("D9","D9"),(C,C))
    rows={k:(Q(v.get(0,0))+r*v.get(1,0),[Q(v.get(i,0)) for i in range(2,11)])
          for k,v in forms.items() if all(i<11 for i in v) and any(i>=2 for i in v)}
    count=verify_two_frame_joint(x,active_pos,h,H,pair.metric("D9"),E,r)
    subsets={"all_facet_heights":{k:v for k,v in rows.items() if k.startswith("h0_")},
             "all_one_endpoint_affine_factors":rows}
    assert list(map(len,subsets.values()))==[9,22]
    if args.floor_70:
        floors={f"floor_70_{i}":(-Q(1,70),[Q(int(i==j)) for j in range(9)]) for i in range(9)}
        subsets["all_one_endpoint_affine_factors_and_floor_70"]={**rows,**floors}
    for l,rr in combinations_with_replacement(pair.TYPES,2):
        if l==rr=="D9":continue
        tag="diameter_"+(l+"_"+rr).replace(":","_")
        pos=pair.cell(tag,pair.metric(l),cs[l],pair.metric(rr),cs[rr],l==rr,(l,rr))["coord"]
        assert all(x[pos(i,j)]==0 for i in range(101) for j in range(101))
    rng=np.random.default_rng(190127);start=monotonic();results={}
    for i,(name,scope) in enumerate(subsets.items()):
        results[name]=scope_search(h,H,C,E,scope,start+args.seconds*(i+1)/len(subsets),np,rng)
        if results[name]["mode"]!="unresolved":
            floor=Q(1,70) if "floor_70_0" in scope else Q(0)
            bound=floor*floor/E-r
            results[name].update(two_frame_moment_entries=count,pointwise_cross_normal_bound=bound,
                                 all_cross_walls_strictly_ultraparallel=bound>r,
                                 cross_wall_quantity="Z_ij=-r(n_i.e_j)")
        print(name,results[name]["mode"],results[name].get("positive_terms"),flush=True)
    report=dict(status="EXACT_RADIAL_DIVISOR_LAW_SEARCH",model_sha256=reg,point_sha256=ph,r=r,E=E,
                exact_cases=results,zero_cells=zero,worker_sha256=gate.file_digest(Path(__file__)),
                checked_two_frame_formula_entries=count,elapsed_seconds=monotonic()-start,accepted_bounds_changed=False)
    conic.write_json(out,report)


if __name__=="__main__":main()
