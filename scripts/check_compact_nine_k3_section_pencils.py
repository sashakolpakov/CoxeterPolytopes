"""Certify real parameter intervals in every edge-perpendicular K3 section pencil."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from functools import lru_cache
from itertools import combinations, permutations, product
import json
from pathlib import Path

import sympy as sp
from solve_compact_distance_lp import ROOT, inherited_lock
from search_compact_nine_k3_nef_transverse_sections import SOURCE, incidence_metric, pencil_data


t=sp.symbols("t")


def edge_orbits(roots,wall_products,edges):
    # Permutations of the three outer roots in either D4 and interchange
    # of the D4 copies are integral isometries in the given root coordinates.
    root_ids={tuple(r):i for i,r in enumerate(roots)}
    vertex_ids={tuple(i for i,z in enumerate(v) if not z):k for k,v in enumerate(wall_products)}
    assert len(vertex_ids)==len(wall_products)
    edge_ids={(i,j):k for k,(i,j,_,_) in enumerate(edges)}
    actions=[]
    for p,q,swap in product(permutations([0,2,3]),permutations([0,2,3]),(False,True)):
        p=(p[0],1,p[1],p[2]);q=(q[0],1,q[1],q[2])
        a,b=(6,2) if swap else (2,6)
        perm=(0,1)+tuple(a+h for h in p)+tuple(b+h for h in q)+(10,)
        image=[root_ids[tuple(r[h] for h in perm)] for r in roots]
        actions.append([vertex_ids[tuple(sorted(image[i] for i in v))] for v in vertex_ids])
    seen=set()
    result=[]
    for k,(i,j,_,_) in enumerate(edges):
        if k in seen:
            continue
        orbit={edge_ids[tuple(sorted([p[i],p[j]]))] for p in actions}
        assert k in orbit and not orbit&seen
        result.append((k,sorted(orbit)))
        seen.update(orbit)
    assert len(seen)==len(edges)
    return result


def sign(n):
    return (n>0)-(n<0)


def local_graph(ids,ws,gram):
    adj={i:[] for i in ids}
    for i,j in combinations(ids,2):
        w=gram[i][j]
        assert w in (0,1)
        if ws[i]*ws[j]<0:
            if not w:
                return None
            continue
        if w or ws[i]*ws[j]>0:
            heavy=bool(w and (ws[i] or ws[j]))
            adj[i].append((j,heavy))
            adj[j].append((i,heavy))
    pending=set(ids)
    while pending:
        start=pending.pop()
        stack=[start]
        comp={start}
        while stack:
            for j,_ in adj[stack.pop()]:
                if j in pending:
                    comp.add(j)
                    pending.remove(j)
                    stack.append(j)
        n=len(comp)
        deg=sorted(len(adj[i]) for i in comp)
        doubles={(min(i,j),max(i,j)) for i in comp for j,h in adj[i] if h}
        if sum(deg)!=2*(n-1) or deg[-1]>3 or deg.count(3)>1 or len(doubles)>1:
            return None
        if doubles:
            i,j=next(iter(doubles))
            if deg[-1]>2 or (len(adj[i])>1 and len(adj[j])>1 and n!=4):
                return None
        elif deg[-1]==3:
            c=next(i for i in comp if len(adj[i])==3)
            arms=[]
            for v,_ in adj[c]:
                d,last=1,c
                while len(adj[v])==2:
                    last,v=v,next(w for w,_ in adj[v] if w!=last)
                    d+=1
                arms.append(d)
            a,b,c=sorted(arms)
            if not (a==1 and (b==1 or (b==2 and c<=4))):
                return None
    # If there is a mandatory adjacent third node, any nonzero edge ij in
    # a spherical completion has order at most five. Otherwise ij may be I2(m).
    return {(i,j) for i,j in combinations(ids,2)
            if any(z!=j for z,_ in adj[i]) or any(z!=i for z,_ in adj[j])}


def classify(t0,data,ideal,edges,gram,cache):
    rv,wr,_=data
    n=t0.numerator; d=t0.denominator-n
    vs=[sign(d*a+n*b) for a,b in rv]
    if any(not vs[k] for k in ideal):
        return "contains_cusp",set()
    ws=tuple(sign(d*a+n*b) for a,b in wr)
    pos=sum(1<<i for i,z in enumerate(ws) if z>0)
    neg=sum(1<<i for i,z in enumerate(ws) if z<0)
    valid=set()
    for u,v,ids,mask in edges:
        if vs[u]*vs[v]>=0:
            continue
        if (mask&pos).bit_count()>2 or (mask&neg).bit_count()>2 or (mask&(pos|neg)).bit_count()>3:
            return "tilt_count",set()
        key=ids,mask&pos,mask&neg
        if key not in cache:
            cache[key]=local_graph(ids,ws,gram)
        if cache[key] is None:
            return "spherical_graph",set()
        valid.update(cache[key])
    return "apply_angles",valid


def rational(x):
    return sp.Rational(x.numerator,x.denominator)


def angular_obstruction(data,vv,i,j,gram):
    _,wr,(A,B,C,D)=data
    def lin(a,b):
        return sp.Poly(a+(b-a)*t,t,domain=sp.QQ)
    a,b=lin(A,B),lin(C,D)
    L=-(a*a*vv[j][j]-2*a*b*vv[i][j]+b*b*vv[i][i])
    x=[lin(a,b) for a,b in wr]
    @lru_cache(None)
    def option(pair):
        i,j=pair
        prod=L*gram[i][j]+x[i]*x[j]
        den=(2*L-x[i]*x[i])*(2*L-x[j]*x[j])
        if den.is_zero:
            return None
        z=4*prod*prod
        common=sp.gcd(z,den)
        z,den=z.exquo(common),den.exquo(common)
        terms=[z,z-den,z-2*den,z*z-3*z*den+den*den]
        if any(f.is_zero for f in terms):
            return None
        return sp.prod(terms).sqf_part().monic()
    return option


def roots_in(poly,left,right):
    a,b=rational(left),rational(right)
    if a==b:
        return int(poly.eval(a)==0)
    # count_roots includes endpoints; intervals are relatively open here.
    return int(poly.count_roots(a,b))-int(poly.eval(a)==0)-int(poly.eval(b)==0)


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh path with assertions enabled")
    src=json.loads(SOURCE.read_bytes())
    gram,vv,vw,ideal,edge_list=incidence_metric(src)
    edges=[(i,j,ids,sum(1<<k for k in ids)) for i,j,ids in edge_list]
    orbits=edge_orbits(src["rank11_22_reconstruction"]["simple_roots"],vw,edges)
    details=[];remaining=[];counts=Counter();cache={}
    for rep,group in orbits:
        i,j,_,_=edges[rep]
        data=pencil_data(i,j,vv,vw)
        options=angular_obstruction(data,vv,i,j,gram)
        breaks=sorted({Fraction(0),Fraction(1)}|{Fraction(a,a-b) for a,b in data[0]+data[1] if a*b<0})
        parts=list(zip(breaks,breaks[1:]))+[(u,u) for u in breaks[1:-1]]
        local=Counter()
        for left,right in parts:
            probe=(left+right)/2
            status,valid=classify(probe,data,ideal,edges,gram,cache)
            if status=="apply_angles":
                running=None
                for pair in sorted(valid):
                    f=options(pair)
                    if f is not None:
                        running=f if running is None else sp.gcd(running,f)
                        if running.degree()==0 or not roots_in(running,left,right):
                            status="bounded_ridge_angle"
                            break
                if status=="apply_angles":
                    remaining.append(dict(pencil=rep,parents=[i,j],left=str(left),right=str(right),
                                          possible_polynomial=str(running.as_expr()) if running is not None else None))
            key=("point" if left==right else "interval")+"_"+status
            local[key]+=1
            counts[key]+=len(group)
        details.append(dict(representative=rep,axis=[i,j],orbit=group,statuses=dict(local)))
    result=dict(parent="R11_UD4D4A1",edge_count=len(edges),orbit_count=len(orbits),totals=dict(counts),
                remaining=remaining,orbits=details,
                source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in
                              (Path(__file__).resolve(),Path(__file__).with_name("search_compact_nine_k3_nef_transverse_sections.py").resolve(),SOURCE)})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print("Edge pencils",len(edges),"orbits",len(orbits),"piece counts",dict(counts),"remaining classes",len(remaining))


if __name__=="__main__":
    main()
