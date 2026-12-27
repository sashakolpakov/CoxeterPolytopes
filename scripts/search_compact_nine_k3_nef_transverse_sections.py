"""Cut the 22-wall K3 nef chamber by pencils perpendicular to its edges."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import reduce
from hashlib import sha256
from itertools import combinations
from math import gcd
import json
from pathlib import Path

from sympy import Matrix, ilcm
from solve_compact_distance_lp import ROOT, inherited_lock


SOURCE=ROOT/"data/enumerations/k3_rank11_14_literal_vinberg_volume.json"


def primitive(v):
    v=list(v)
    g=reduce(gcd,v,0)
    assert g>0
    return tuple(int(x)//g for x in v)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def rays_and_edges(forms):
    rows=Matrix(forms)
    basis=rows.T.rref()[1]
    assert len(basis)==11
    inverse=rows[list(basis),:].inv()
    rays={}
    for i in range(11):
        col=inverse[:,i]
        den=int(ilcm(*(z.q for z in col)))
        rays[primitive([int(x*den) for x in col])]=sum(1<<b for j,b in enumerate(basis) if j!=i)
    for b,row in enumerate(forms):
        if b in basis:
            continue
        old=list(rays.items())
        products=[dot(row,r) for r,m in old]
        add={r:m|((1<<b) if y==0 else 0) for (r,m),y in zip(old,products) if y>=0}
        # Two rays form an edge exactly when no third ray lies in the
        # smallest face containing both. Intermediate cones remain pointed.
        for i,((u,mu),s) in enumerate(zip(old,products)):
            if s<=0:
                continue
            for j,((v,mv),t) in enumerate(zip(old,products)):
                if t>=0:
                    continue
                common=mu&mv
                if common.bit_count()<9 or any(k!=i and k!=j and (m&common)==common for k,(_,m) in enumerate(old)):
                    continue
                w=primitive([s*x-t*y for x,y in zip(v,u)])
                add[w]=common|(1<<b)
        rays=add
    rr=sorted(rays)
    masks=[rays[v] for v in rr]
    for v,m in zip(rr,masks):
        values=[dot(f,v) for f in forms]
        assert min(values)>=0 and m==sum(1<<i for i,z in enumerate(values) if not z)
    edges=[]
    for (i,mu),(j,mv) in combinations(enumerate(masks),2):
        common=mu&mv
        if common.bit_count()<9 or any(k!=i and k!=j and (s&common)==common for k,s in enumerate(masks)):
            continue
        active=tuple(k for k in range(len(forms)) if common>>k&1)
        assert len(active)==9
        edges.append((i,j,active))
    return rr,edges


def incidence_metric(source):
    roots=source["rank11_22_reconstruction"]["simple_roots"]
    B=Matrix.zeros(11)
    B[0,1]=B[1,0]=1
    for j in range(2,11):
        B[j,j]=-2
    for i,j in ((2,3),(3,4),(3,5),(6,7),(7,8),(7,9)):
        B[i,j]=B[j,i]=1
    forms=[[int(x) for x in row] for row in (Matrix(roots)*B).tolist()]
    gram=[[dot(f,r) for r in roots] for f in forms]
    assert all(gram[i][i]==-2 for i in range(22))
    assert all(gram[i][j]>=0 for i,j in combinations(range(22),2))
    rays,edges=rays_and_edges(forms)
    ray_wall=[[dot(f,v) for f in forms] for v in rays]
    ray_gram=[[int(x) for x in row] for row in (Matrix(rays)*B*Matrix(rays).T).tolist()]
    ideal={i for i in range(len(rays)) if ray_gram[i][i]==0}
    assert len(rays)==210 and len(ideal)==25 and len(edges)==1343
    assert all(ray_gram[i][i]>=0 for i in range(len(rays)))
    return gram,ray_gram,ray_wall,ideal,edges


def pencil_data(i,j,vv,vw):
    # q=(1-t)v_i+t v_j, h=<v_i,q>v_j-<v_j,q>v_i. The pair (A,B)
    # encodes a form as (1-t)A+tB. With d=numerator and b=denominator,
    # evaluating (b-d)A+dB clears every common denominator.
    A,B=vv[i][i],vv[i][j]
    C,D=vv[j][i],vv[j][j]
    def pair(x,y):
        return A*y-C*x,B*y-D*x
    rv=[pair(x,y) for x,y in zip(vv[i],vv[j])]
    wr=[pair(x,y) for x,y in zip(vw[i],vw[j])]
    return rv,wr,(A,B,C,D)


def sample(t,data,i,j,vv,gram,ideal,edges):
    rv,wr,(A,B,C,D)=data
    k=t.numerator
    l=t.denominator-k
    signs=[l*x+k*y for x,y in rv]
    if any(signs[v]==0 for v in ideal):
        return "contains_cusp",None
    x=[l*s+k*t0 for s,t0 in wr]
    pos=sum(1<<i for i,z in enumerate(x) if z>0)
    neg=sum(1<<i for i,z in enumerate(x) if z<0)
    # Test all transverse edges before examining any nonsimple intersection.
    crossed=[]
    for a,b,ids,mask in edges:
        if signs[a]*signs[b]>=0:
            continue
        if (mask&pos).bit_count()>2 or (mask&neg).bit_count()>2 or (mask&(pos|neg)).bit_count()>3:
            return "sign_obstruction",dict(edge=[a,b],wall_ids=ids,positive=pos&mask,negative=neg&mask)
        crossed.append(ids)
    if not all(signs):
        return "finite_vertex_in_section",None
    aa,bb=l*A+k*B,l*C+k*D
    L=-(aa**2*vv[j][j]-2*aa*bb*vv[i][j]+bb**2*vv[i][i])
    assert L>0 and crossed
    pairs=set(e for ids in crossed for e in combinations(ids,2))
    for a,b in sorted(pairs):
        prod=L*gram[a][b]+x[a]*x[b]
        den=(2*L-x[a]**2)*(2*L-x[b]**2)
        assert den>0
        value=Fraction(4*prod**2,den)
        if prod<0 or value not in (0,1,2,3):
            return "forbidden_ridge",dict(wall_pair=[a,b],positive_intersection=prod>0,four_cosine_squared=str(value))
    return "compact_coxeter_sample",dict(facets=sorted(set(k for ids in crossed for k in ids)),vertices=len(crossed))


def main():
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--exhaustive-pencils",default=8,type=int)
    args=parser.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh path with assertions enabled")
    source=json.loads(SOURCE.read_bytes())
    gram,vv,vw,ideal,edges=incidence_metric(source)
    edges=[(i,j,ids,sum(1<<k for k in ids)) for i,j,ids in edges]
    totals=Counter()
    intervals=Counter()
    exact_points=Counter()
    examples={}
    for ei,(i,j,ids,mask) in enumerate(edges):
        data=pencil_data(i,j,vv,vw)
        rv,wr,_=data
        t=next(Fraction(1,q) for q in range(2,300) if all((q-1)*a+b for a,b in rv))
        status,w=sample(t,data,i,j,vv,gram,ideal,edges)
        totals[status]+=1
        if status not in examples or status=="compact_coxeter_sample":
            examples.setdefault(status,[]).append(dict(parent_edge=[i,j],t=str(t),obstruction=w))
        if ei>=args.exhaustive_pencils:
            continue
        splits={Fraction(0),Fraction(1)}
        for a,b in rv+wr:
            if a*b<0:
                splits.add(Fraction(a,a-b))
        splits=sorted(splits)
        for s,t0 in zip(splits,splits[1:]):
            test=(s+t0)/2
            st,_=sample(test,data,i,j,vv,gram,ideal,edges)
            # The sign obstruction persists on the whole open interval.
            # An individual forbidden rational angle excludes only its sample.
            intervals[st]+=1
        for t0 in splits[1:-1]:
            st,w=sample(t0,data,i,j,vv,gram,ideal,edges)
            exact_points[st]+=1
            if st=="compact_coxeter_sample":
                examples.setdefault(st,[]).append(dict(parent_edge=[i,j],t=str(t0),geometry=w))
    result=dict(parent="R11_UD4D4A1",parent_vertices=len(vv),parent_cusps=len(ideal),parent_edges=len(edges),
                ray_order="lexicographic primitive positive rays in archived simple-root coordinates",
                sampled_compact_sections=dict(totals),examples=examples,
                exhaustive_pencils=min(args.exhaustive_pencils,len(edges)),open_intervals=dict(intervals),
                interior_critical_slopes=dict(exact_points),
                input_sha256=sha256(SOURCE.read_bytes()).hexdigest(),checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(dict(samples=totals,intervals=intervals,critical=exact_points))


if __name__=="__main__":
    main()
