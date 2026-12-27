"""Check the residual real polar flats against positive dependencies and intrinsic angles."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import reduce
from hashlib import sha256
from itertools import combinations
from math import gcd
import json
from pathlib import Path

import numpy as np
import sympy as sp
from flint import fmpz_mat
from scipy.optimize import linprog

from solve_compact_distance_lp import ROOT, inherited_lock
from search_compact_nine_k3_nef_transverse_sections import SOURCE, incidence_metric
from check_compact_nine_k3_section_pencils import angular_obstruction, classify, roots_in
from check_compact_nine_k3_transverse_flats import edge_tables, wall_actions


def geometry_basis(gram,vw,mask):
    base=list(sp.Matrix(gram).rref()[1])
    assert len(base)==11
    zero=[j for j in range(len(gram)) if mask>>j&1]
    M=[[gram[i][j] for i in base] for j in zero]
    k,dim=fmpz_mat(M).nullspace()
    basis=[]
    for col in range(dim):
        v=[int(k[i,col]) for i in range(11)]
        div=reduce(gcd,v)
        basis.append([x//div for x in v])
    def evaluate(row):
        return tuple(sum(c*row[i] for c,i in zip(v,base)) for v in basis)
    wr=[evaluate(row) for row in gram]
    rv=[evaluate(row) for row in vw]
    GG=[[sum(c*wr[i][u] for c,i in zip(v,base)) for u in range(dim)] for v in basis]
    assert all((not any(wr[i]))==bool(mask>>i&1) for i in range(len(gram)))
    return rv,wr,GG


def components(mask,edges,tables,n):
    parent=list(range(n))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    for (u,v,ids),ok in zip(edges,tables):
        non=sum(1<<i for i,j in enumerate(ids) if not mask>>j&1)
        if not ok[non]:
            i,j=root(u),root(v)
            parent[i]=j
    ids={}
    for i in range(n):
        ids.setdefault(root(i),[]).append(i)
    return list(ids.values())


def positive_dependence(ids,rv):
    seen={}
    for i in ids:
        div=reduce(gcd,rv[i])
        assert div>0
        v=tuple(x//div for x in rv[i])
        neg=tuple(-x for x in v)
        if neg in seen:
            j=seen[neg]
            return [i,j],[str(Fraction(1,div)),str(Fraction(1,reduce(gcd,rv[j])))]
        seen[v]=i
    dim=len(rv[0])
    if len(seen)<3:
        return None
    vec=list(seen)
    mat=np.array(vec,dtype=float).T
    bound=mat.max(axis=1)-mat.min(axis=1)
    mat/=np.maximum(bound,1)[:,None]
    sol=linprog(np.zeros(len(vec)),A_eq=np.vstack((mat,np.ones(len(vec)))),b_eq=[0]*dim+[1],
                bounds=(0,None),method="highs")
    if not sol.success:
        return None
    selected=[seen[vec[k]] for k,w in enumerate(sol.x) if w>1.e-9]
    if not selected:
        return None
    null=sp.Matrix([rv[i] for i in selected]).T.nullspace()
    if len(null)!=1:
        return None
    w=null[0]
    if all(x<0 for x in w):
        w=-w
    if all(x>0 for x in w):
        return selected,[str(x) for x in w]
    return None


def rational_section(heights,pairings,GG,gram,edges):
    L=-GG
    assert L>0
    pairs=set()
    for u,v,ids,mask in edges:
        if heights[u]*heights[v]<0:
            pairs.update(combinations(ids,2))
    assert pairs
    for i,j in pairs:
        v=L*gram[i][j]+pairings[i]*pairings[j]
        d=(2*L-pairings[i]**2)*(2*L-pairings[j]**2)
        assert d>0
        if v<0 or Fraction(4*v*v,d) not in (0,1,2,3):
            return False
    return True


def two_dimensional(rv,wr,GG,mask,rank,gram,ideal,edges,cache):
    report=Counter()
    survivors=[]
    for sg in (1,-1):
        ri=[(a,sg*b) for a,b in rv]
        wi=[(a,sg*b) for a,b in wr]
        gg=[[GG[0][0],sg*GG[0][1]],[sg*GG[1][0],GG[1][1]]]
        data=ri,wi,(0,1,-1,0)
        angle=angular_obstruction(data,gg,0,1,gram)
        splits=sorted({Fraction(0),Fraction(1)}|{Fraction(a,a-b) for a,b in ri+wi if a*b<0})
        # Internal arrangement boundaries belong either to a flat of higher
        # rank or to a hyperplane containing an original vertex. The axes of
        # the chosen basis are covered by separately checking t=0 and t=1.
        pieces=list(zip(splits,splits[1:]))
        if sg==1:
            pieces.extend([(Fraction(0),Fraction(0)),(Fraction(1),Fraction(1))])
        for l,r in pieces:
            probe=(l+r)/2
            a,b=probe.denominator-probe.numerator,probe.numerator
            heights=[a*u+b*v for u,v in ri]
            pairings=[a*u+b*v for u,v in wi]
            if not all(heights) or any(z==0 and not mask>>i&1 for i,z in enumerate(pairings)) or not min(heights)<0<max(heights):
                report["nongeneric_or_other_flat_or_outside"]+=1
                continue
            status,valid=classify(probe,data,ideal,edges,gram,cache)
            if status=="apply_angles":
                if l==r:
                    if not rational_section(heights,pairings,a*a*gg[0][0]+2*a*b*gg[0][1]+b*b*gg[1][1],gram,edges):
                        status="rational_angle"
                else:
                    runner=None
                    for pair in sorted(valid):
                        f=angle(pair)
                        if f is not None:
                            runner=f if runner is None else sp.gcd(runner,f)
                            if runner.degree()==0 or not roots_in(runner,l,r):
                                status="bounded_ridge_angle"
                                break
            if status=="apply_angles":
                survivors.append(dict(sg=sg,left=str(l),right=str(r)))
            report[status]+=1
    return dict(report),survivors


def main():
    inherited_lock()
    p=ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    out=(ROOT/args.out).resolve(); inp=(ROOT/args.input).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh path with assertions enabled")
    first=json.loads(inp.read_bytes())
    assert all(sha256((ROOT/k).read_bytes()).hexdigest()==v for k,v in first["source_sha256"].items())
    roots=json.loads(SOURCE.read_bytes())["rank11_22_reconstruction"]["simple_roots"]
    gram,vv,vw,ideal,raw=incidence_metric(json.loads(SOURCE.read_bytes()))
    tables=edge_tables(raw,wall_actions(roots),gram)
    edges=[(i,j,ids,sum(1<<k for k in ids)) for i,j,ids in raw]
    cache={}
    totals=Counter()
    remaining=[];records=[]
    for case in first["surviving_flats"]:
        mask=case["flat"]
        rv,wr,GG=geometry_basis(gram,vw,mask)
        null=[i for i,v in enumerate(rv) if not any(v)]
        extra={}
        if null:
            status="forced_cusp" if ideal.intersection(null) else "forced_old_vertex"
            extra["vertex"]=min(ideal.intersection(null) or null)
        else:
            groups=components(mask,raw,tables,len(vw))
            assert len(groups)==case["components"]
            status="residual"
            if len(GG)==1:
                h=[v[0] for v in rv];x=[v[0] for v in wr]
                if not min(h)<0<max(h) or any(min(h[i] for i in group)<0<max(h[i] for i in group) for group in groups):
                    status="unique_pole_signs"
                elif not rational_section(h,x,GG[0][0],gram,edges):
                    status="unique_pole_angle"
                else:
                    status="COMPACT_COXETER_SECTION"
            else:
                for group in sorted(groups,key=len,reverse=True):
                    dep=positive_dependence(group,rv)
                    if dep:
                        status="positive_dependence"
                        extra["vertices"],extra["weights"]=dep
                        break
                if status=="residual" and len(GG)==2:
                    pieces,remaining_slopes=two_dimensional(rv,wr,GG,mask,case["rank"],gram,ideal,edges,cache)
                    extra["slope_statuses"]=pieces
                    if remaining_slopes:
                        extra["slopes"]=remaining_slopes
                    else:
                        status="all_projective_slopes"
        if status in ("residual","COMPACT_COXETER_SECTION"):
            remaining.append(dict(**case,**extra))
        totals[status]+=case["orbit"]
        records.append(dict(flat=mask,status=status,**extra))
    files=(Path(__file__).resolve(),inp)
    report=dict(parent=first["parent"],flat_totals=dict(totals),records=records,remaining=remaining,
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in files})
    out.write_text(json.dumps(report,indent=2)+"\n")
    print("Full-orbit counts",totals,"residual representatives",len(remaining),flush=True)


if __name__=="__main__":
    main()
