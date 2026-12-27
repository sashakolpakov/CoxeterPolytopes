"""Price shared physical walls on the same two spherical frames at a fixed diameter."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


def negative_vector(matrix):
    """Return an exact direction of negative quadratic value, or verify PSD."""
    n=len(matrix)
    m=[row[:] for row in matrix]
    basis=[[Q(int(i==j)) for i in range(n)] for j in range(n)]
    assert all(m[i][j]==m[j][i] for i in range(n) for j in range(i))
    for i in range(n):
        p=m[i][i]
        if p<0:
            return basis[i]
        for j in range(i+1,n):
            a=m[i][j]
            if not a:
                continue
            if not p:
                t=(abs(m[j][j])+1)/(2*a)
                return [x-t*y for x,y in zip(basis[j],basis[i])]
            t=a/p
            basis[j]=[x-t*y for x,y in zip(basis[j],basis[i])]
            for k in range(j,n):
                m[j][k]=m[k][j]=m[j][k]-t*m[i][k]
    return None


def bilinear(matrix,x,y):
    return sum(a*b*matrix[i][j] for i,a in enumerate(x) if a for j,b in enumerate(y) if b)


def solve_rows(rows,n,cap_ids):
    """Numerical discovery; only the rational primal/Farkas tests below give a result."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix,hstack
    rr,cc,vv=[],[],[]
    for i,(_,a,b) in enumerate(rows):
        for j,v in a.items():
            if v:
                rr.append(i);cc.append(j);vv.append(float(v))
    mat=coo_matrix((vv,(rr,cc)),shape=(len(rows),n)).tocsr()
    res=linprog([0.0]*n+[1.0],A_ub=hstack((mat,-np.ones((len(rows),1)))),
                b_ub=[float(b) for _,_,b in rows],bounds=(0,None),method="highs",
                options={"threads":1,"time_limit":20})
    if not res.success:
        return [],None,dict(status=int(res.status),message=str(res.message))
    points=[]
    for scale in (10**9,10**14):
        x=[Q(max(0,round(v*scale)),scale) for v in res.x[:n]]
        if all(sum(c*x[j] for j,c in a.items())<=b for _,a,b in rows):
            points.append(x)
    cert=None
    for scale in (10**9,10**14):
        y={i:Q(max(0,round(-v*scale)),scale) for i,v in enumerate(res.ineqlin.marginals) if v<0}
        sums=[Q(0)]*n
        for i,t in y.items():
            for j,c in rows[i][1].items():
                sums[j]+=t*c
        for j,c in enumerate(sums):
            if c<0:
                fix=cap_ids[j]
                assert rows[fix][1][j]==1 and all(v>=0 for v in rows[fix][1].values())
                t=-c
                y[fix]=y.get(fix,Q(0))+t
                for h,w in rows[fix][1].items():
                    sums[h]+=t*w
        rhs=sum(t*rows[i][2] for i,t in y.items())
        if rhs<0:
            assert all(t>=0 for t in y.values())
            assert all(sum(t*rows[i][1].get(j,0) for i,t in y.items())>=0 for j in range(n))
            cert=dict(negative_constant=rhs,multipliers={rows[i][0]:t for i,t in y.items() if t})
            break
    return points,cert,dict(status=int(res.status),phase_one=float(res.fun))


def cell_data(point,left,right,indices,A,B,label,finite_r):
    """Work in units E[r²]. A cell of mass zero is checked separately."""
    symmetric=left==right
    def coord(a,b):
        return point[indices(a,b)]
    n=len(A)
    f=list(range(2,2+n))
    g=list(range(2+n,2+2*n))
    z=[[2+2*n+i*n+j for j in range(n)] for i in range(n)]
    d=coord(1,1)
    mass=coord(0,0)
    assert d==finite_r**2*mass and coord(0,1)==finite_r*mass
    variables=[(i,j) for i,j in product(range(n),repeat=2) if not symmetric or i<=j]
    positions={ij:s for s,ij in enumerate(variables)}
    def var(i,j):
        return positions[min(i,j),max(i,j)] if symmetric else positions[i,j]
    if not mass:
        assert all(not coord(i,j) for i in range(2+2*n+n*n) for j in range(i+1))
        return dict(status="EXACT_ZERO_MASS",cell=label)
    assert d>0
    axes=[v for row in z for v in row]
    assert all(coord(1,a)==finite_r*coord(0,a) for a in axes+f+g)
    facts={}
    direct=[]
    def test(name,v):
        if v<0:
            direct.append((name,v))
    for i,a in enumerate(f+g):
        for j,b in enumerate((f+g)[:i+1]):
            test(f"height_product_{i}_{j}",coord(a,b))
    for i,j in product(range(n),repeat=2):
        test(f"own_height_cross_{i}_{j}",coord(f[i],z[i][j]))
        test(f"other_height_cross_{i}_{j}",coord(g[j],z[i][j]))
    rows=[]
    groups=[]
    cap_ids={}
    for reverse in (False,True):
        G=A if reverse else B
        side="left" if reverse else "right"
        factors=[[Q(1),*[-v for v in row]] for row in G]
        for i in range(n):
            pairs=[var(j,i) if reverse else var(i,j) for j in range(n)]
            assert len(set(pairs))==n
            local=[1,*[z[j][i] if reverse else z[i][j] for j in range(n)]]
            matrix=[[coord(a,b)/d for b in local] for a in local]
            name=f"{side}_{i}"
            groups.append((name,matrix,factors,pairs))
            for a,b in combinations_with_replacement(range(n+1),2):
                coeff={p:v[a]*v[b] for p,v in zip(pairs,factors) if v[a]*v[b]}
                if a==b==0:
                    for p in pairs:
                        cap_ids[p]=len(rows)
                rows.append((f"{name}_entry_{a}_{b}",coeff,matrix[a][b]))
                test(f"{name}_simple_lower_{a}_{b}",matrix[a][b]-min([Q(0),*coeff.values()]))
    conflicts=set()
    for (i,j),(k,l) in combinations(product(range(n),repeat=2),2):
        if i==k or j==l or A[i][k]==B[j][l]:
            continue
        a,b=sorted((var(i,j),var(k,l)))
        # Same-type orientation identification equates the marginals, not the events.
        if a==b:
            coeff={a:Q(2)}
        else:
            coeff={a:Q(1),b:Q(1)}
        if (a,b) not in conflicts:
            conflicts.add((a,b))
            rows.append((f"incompatible_shared_events_{a}_{b}",coeff,Q(1)))
    facts.update(simple_violations=direct,matching_variables=len(variables),
                 incompatible_event_bounds=len(conflicts),entrywise_rows=len(rows)-len(conflicts))
    all_lower=[(coord(a,b)-finite_r*(coord(0,a)+coord(0,b))+d)/mass
               for i,a in enumerate(axes) for b in axes[i:]]
    mixed=[-v/(2*finite_r*(1-finite_r)) for v in all_lower if v<0]
    counts=dict(unordered_shifted_negative=sum(v<0 for v in all_lower),
                negative_unshifted_mixed_products_no_sharing=sum(coord(a,b)<0 for i,a in enumerate(axes) for b in axes[i:]),
                most_negative_shifted=min(all_lower),maximum_required_mixed_probability_with_sharing=max(mixed,default=Q(0)))
    if direct:
        return dict(status="EXACT_NECESSARY_ROW_VIOLATION",cell=label,**facts,spectrum=counts)
    proposed=[[Q(0)]*len(variables)]
    runs=[]
    cut_records={}
    solution=None
    cert=None
    for turn in range(12):
        if turn:
            proposed,cert,run=solve_rows(rows,len(variables),cap_ids)
            runs.append(run)
            if cert or not proposed:
                break
        for x in proposed:
            if any(sum(a*x[j] for j,a in row.items())>rhs for _,row,rhs in rows):
                continue
            problems=[]
            for name,M,V,idx in groups:
                R=[[M[a][b]-sum(x[p]*v[a]*v[b] for v,p in zip(V,idx))
                    for b in range(n+1)] for a in range(n+1)]
                assert all(y>=0 for arr in R for y in arr)
                t=negative_vector(R)
                if t is None:
                    continue
                assert bilinear(R,t,t)<0
                co={p:sum(a*b for a,b in zip(v,t))**2 for p,v in zip(idx,V)}
                tag=f"{name}_psd_{turn}"
                problems.append((tag,co,bilinear(M,t,t)))
                cut_records[tag]=t
            if not problems:
                solution=x
                break
            rows.extend(problems)
            break
        if solution is not None:
            break
    facts.update(numerical_proposals=runs,psd_cut_directions=cut_records)
    if cert:
        return dict(status="EXACT_SHARED_MATCHING_INFEASIBLE_FOR_POINT",cell=label,farkas=cert,**facts,spectrum=counts)
    if solution is None:
        return dict(status="SHARED_MATCHING_UNRESOLVED_FOR_POINT",cell=label,**facts,spectrum=counts)
    by_pair={}
    unavailable=[]
    for i,j in product(range(n),repeat=2):
        s=solution[var(i,j)]
        mean=coord(0,z[i][j])/mass
        second=coord(z[i][j],z[i][j])/mass
        mean2=mean+finite_r*s
        second2=second-finite_r**2*s
        if mean2==second2==0:
            b,w=Q(0),Q(0)
        elif mean2>0 and second2>0:
            b=second2/mean2
            w=mean2*mean2/second2
        else:
            unavailable.append([i,j]);continue
        if w<0 or w+s>1 or (w and not finite_r<b<=1):
            unavailable.append([i,j]);continue
        ordinary=1-s-w
        assert ordinary>=0 and -finite_r*s+w*b==mean and finite_r**2*s+w*b*b==second
        by_pair[f"{i}_{j}"]=dict(shared_probability=s,ordinary_orthogonal_probability=ordinary,
                                  disjoint_probability=w,disjoint_scaled_contact=b)
    if not any(solution):
        counts["maximum_required_mixed_probability_without_sharing"]=2*counts["maximum_required_mixed_probability_with_sharing"]
    counts.update(single_pair_orthogonal_disjoint_decompositions=by_pair,
                  single_pair_decompositions_not_recovered=unavailable)
    return dict(status="EXACT_SHARED_MATCHING_LOCAL_MOMENTS_FEASIBLE",cell=label,
                fraction_of_r_squared={f"{i}_{j}":solution[var(i,j)] for i,j in product(range(n),repeat=2)},
                residual_psd_blocks=len(groups),**facts,spectrum=counts)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    p=ArgumentParser(description=__doc__)
    for arg in ("model","point","output"):
        p.add_argument("--"+arg,type=Path,required=True)
    args=p.parse_args()
    folder,path,out=((ROOT/v).resolve() for v in (args.model,args.point,args.output))
    assert all(v.is_relative_to(ROOT/"results") for v in (folder,path,out)) and path.is_relative_to(folder) and not out.exists()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import compact_diameter_pair as full, conic, solver_gate as gate
    def read(p):
        return json.loads(p.read_bytes())
    src=read(path.parent/"result.json")
    assert src["status"]=="EXACT_ORIGINAL_SDP_FEASIBLE_AT_CONSTANT_DIAMETER"
    model=folder/"model.json"
    sha=gate.file_digest(model)
    gate.check_registered_input(sha,folder/"registration/result.json")
    assert src["source_bindings"][str(model.relative_to(ROOT))]==sha
    files=[Path(__file__),model,folder/"registration/result.json",path,path.parent/"result.json",
           Path(conic.__file__),Path(full.__file__),Path(gate.__file__)]
    def pins():
        return {str(v.relative_to(ROOT)):gate.file_digest(v) for v in files}
    before=pins()
    point={k:Q(v) for k,v in read(path).items()}
    assert conic.digest_bytes(conic.canonical(point))==src["point_sha256"]
    problem=conic.read_model(model)
    assert set(point)==set(problem["variables"])
    matrices={b["name"]:b["entries"] for b in problem["blocks"] if b["name"].startswith("diameter_") and b["name"].endswith("_moment")}
    data=[]
    r=Q(src["reciprocal_cosh"])
    assert 0<r<1
    for l,h in combinations_with_replacement(full.TYPES,2):
        label="diameter_"+(l+"_"+h).replace(":","_")
        mat=matrices[label+"_moment"]
        assert len(mat)==101
        def key(a,b):
            v,=mat[a][b]
            assert mat[a][b][v]==1
            return v
        data.append(cell_data(point,l,h,key,full.metric(l),full.metric(h),label,r))
    assert pins()==before
    result=dict(status="EXACT_SHARED_MATCHING_DIAGNOSTIC",cells=data,reciprocal_cosh=r,
                point_sha256=src["point_sha256"],source_bindings=before,accepted_bounds_changed=False)
    conic.write_json(out,result)
    print(result["status"],[(v["cell"],v["status"]) for v in data],flush=True)


if __name__=="__main__":
    main()
