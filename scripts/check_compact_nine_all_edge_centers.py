"""Uniform angular and distance tests for all covering balls centered on the P8 one-skeleton."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from math import cos,pi
from pathlib import Path

import numpy as np
from flint import arb,ctx
from scipy.optimize import linprog
from check_conway_nine_intersecting_caps import P8,frame,normalized,stack
from solve_compact_distance_lp import ROOT,inherited_lock


def numerical_samples(V,H,vertices,edges,angular):
    angles=np.array([cos(pi/m) for m in range(3,17)])
    vectors=[]
    def add(w,j):
        D=w@V@w
        q=w/np.sqrt(D)
        vals=q@H[:,j]
        small=vals.min()
        contact=.5
        if angular and small>1e-8:
            ratios=vals/small
            for c in angles:
                z=c*ratios
                if all(x>=angles[-1]-1e-7 or min(abs(angles-x))<1e-7 for x in z):
                    contact=c
                    break
            else:
                contact=angles[-1]
        vectors.append(q/np.sqrt(1+small**2/(2*contact**2)))
    for i,v in enumerate(vertices):
        w=np.zeros(41)
        w[i]=1
        add(w,sorted(set(range(11))-set(v)))
    for i,k in edges:
        extra=sorted(set(range(11))-(set(vertices[i])&set(vertices[k])))
        ts=list(np.linspace(0.005,.995,33))
        if angular:
            for a,b in combinations(extra,2):
                for c1 in angles[:4]:
                    for c2 in angles[:4]:
                        L=c1*H[i,b]-c2*H[i,a]
                        R=c1*H[k,b]-c2*H[k,a]
                        if L*R<-1e-12:
                            ts.append(L/(L-R))
        for t in ts:
            w=np.zeros(41)
            w[i],w[k]=1-t,t
            add(w,extra)
    return np.array(vectors)@V


def numerical_centers(V,ineq,vertices):
    rng=np.random.default_rng(1937)
    starts=[np.ones(41)]
    for size in (2,3,5,8,13,21):
        for _ in range(100):
            w=np.zeros(41)
            s=rng.choice(41,size,replace=False)
            w[s]=rng.integers(1,6,size)
            starts.append(w)
    # Include lower-dimensional face barycenters; interior perturbation
    # can be made at the exact checking step.
    groups={}
    for i,v in enumerate(vertices):
        for r in range(2,6):
            for mask in combinations(v,r):
                groups.setdefault(mask,[]).append(i)
    for ids in groups.values():
        w=np.zeros(41)
        w[ids]=1
        starts.append(w)
    W=np.array(starts)
    norms=np.sqrt(np.sum((W@V)*W,axis=1))
    scores=np.zeros(len(W))
    for i in range(0,len(W),32):
        scores[i:i+32]=np.min((W[i:i+32]@ineq.T)/norms[i:i+32,None],axis=1)
    candidates=[(scores[i],W[i]) for i in np.argsort(scores)[-40:][::-1]]
    best=list(candidates)
    # Reverse triangle inequality makes this a homogeneous linear
    # lower approximation to the sampled max-min distance.
    A=np.column_stack((-ineq,np.ones(len(ineq))))
    for _,w in candidates[:12]:
        for _ in range(8):
            tangent=V@w/np.sqrt(w@V@w)
            lp=linprog([0.]*41+[-1.],A_ub=A,b_ub=np.zeros(len(A)),
                       A_eq=np.array([np.append(tangent,0.)]),b_eq=[1.],bounds=(0,None),method="highs")
            if not lp.success:
                break
            new=np.maximum(lp.x[:-1],0)
            value=min(ineq@new)/np.sqrt(new@V@new)
            best.append((value,new.copy()))
            if np.linalg.norm(new/new.sum()-w/w.sum())<1.e-6:
                break
            w=new
    return sorted(best,key=lambda a:-a[0])


def exact_certificate(p,g,vgram,products,points,vertices,edges,angular):
    pv=p*g*stack(points).transpose()
    angles=[arb(1)/2]+[(arb.pi()/m).cos() for m in range(4,17)]
    # Clipped Bernstein coefficients give a strict lower bound over the
    # whole current interval, including the upper tail of possible labels.
    counts={"cells":0,"angular_cells":0,"deepest":0}
    minimum=[]
    def evaluate(i,k,W,lo,hi,depth):
        t0=arb(lo)/2**depth
        t1=arb(hi)/2**depth
        def blend(a,b,t):
            return (1-t)*a+t*b
        x0,x1=[blend(pv[0,i],pv[0,k],t) for t in (t0,t1)]
        def norm(a,b):
            return -1+(vgram[i,k]+1)*(a*(1-b)+b*(1-a))
        A,B,C=x0*x0+norm(t0,t0),x0*x1+norm(t0,t1),x1*x1+norm(t1,t1)
        ls=[(-blend(products[i,j],products[k,j],t0),-blend(products[i,j],products[k,j],t1)) for j in W]
        def bound(label,l0,l1):
            den=2*label*label
            return min((A-l0*l0/den).lower(),(B-l0*l1/den).lower(),(C-l1*l1/den).lower())
        lower=max(bound(angles[0],l0,l1) for l0,l1 in ls)
        if lower>0:
            counts["cells"]+=1
            counts["deepest"]=max(counts["deepest"],depth)
            minimum.append(lower)
            return True
        if angular:
            for ix,(l0,l1) in enumerate(ls):
                if not l0>0 or not l1>0:
                    continue
                def impossible(c):
                    for iy,(k0,k1) in enumerate(ls):
                        if ix==iy:
                            continue
                        left,right=c*k0/l0,c*k1/l1
                        lo1=min(left.lower(),right.lower())
                        hi1=max(left.upper(),right.upper())
                        # All four extra sides are strictly off an interior
                        # edge center; all vertex extras are strictly off too.
                        if hi1<angles[0] or any(lo1>a and hi1<b for a,b in zip(angles,angles[1:])):
                            return True
                    return False
                for m,c in enumerate(angles):
                    margin=bound(c,l0,l1)
                    if margin>0:
                        counts["cells"]+=1
                        counts["angular_cells"]+=1
                        counts["deepest"]=max(counts["deepest"],depth)
                        minimum.append(margin)
                        return True
                    if m==len(angles)-1 or not impossible(c):
                        break
        if depth>=15 or i==k:
            return False
        middle=lo+hi
        return (evaluate(i,k,W,2*lo,middle,depth+1) and
                evaluate(i,k,W,middle,2*hi,depth+1))
    for i,v in enumerate(vertices):
        if not evaluate(i,i,sorted(set(range(11))-set(v)),0,1,0):
            return None
    for i,k in edges:
        if not evaluate(i,k,sorted(set(range(11))-(set(vertices[i])&set(vertices[k]))),0,1,0):
            return None
    counts["strict_minimum_unnormalized_margin"]=str(min(minimum))
    return counts


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    out=(ROOT/ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh output path with assertions enabled")
    ctx.prec=192
    g,vertices,points,a,walls,_,_=frame()
    rows=stack(points)
    vg=rows*g*rows.transpose()
    H=rows*g*stack(walls[:11]).transpose()
    V=np.array([[-float(vg[i,k]) for k in range(41)] for i in range(41)])
    heights=np.array([[-float(H[i,j]) for j in range(11)] for i in range(41)])
    edges=[(i,k) for i,k in combinations(range(41),2) if len(set(vertices[i])&set(vertices[k]))==7]
    assert len(edges)==164
    record=dict(status="NO_CERTIFIED_POINT_IN_SEARCH",edge_count=164,vertex_count=41,passes=[])
    for angular in (False,True):
        if record["status"].startswith("CERTIFIED"):
            break
        test=numerical_samples(V,heights,vertices,edges,angular)
        centers=numerical_centers(V,test,vertices)
        record["passes"].append(dict(angular=angular,samples=len(test),sampled_best_ratio=centers[0][0]))
        tried=set()
        for score,w in centers:
            if score<.999:
                break
            nums=tuple(int(x) for x in np.rint(1000000*w/w.sum()))
            if nums in tried:
                continue
            tried.add(nums)
            terms=[n*points[i] for i,n in enumerate(nums) if n]
            p=normalized(sum(terms[1:],terms[0]),g)
            cert=exact_certificate(p,g,vg,H,points,vertices,edges,angular)
            if cert:
                value=(p-a)*g*stack(walls[12:]).transpose()
                record.update(status="CERTIFIED_ESCAPE_FOR_ALL_VERTEX_AND_EDGE_CENTERS",
                              weights=[[i,n] for i,n in enumerate(nums) if n],certificate=cert,
                              existing_48_outer_products_strict=all(value[0,j]<0 for j in range(value.ncols())))
                break
    record["source_sha256"]={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest()
                              for p in (P8,Path(__file__).resolve(),Path(__file__).with_name("check_conway_nine_intersecting_caps.py").resolve())}
    out.write_text(json.dumps(record,indent=2)+"\n")
    print(record["status"],record.get("weights"),record["passes"],record.get("certificate"),flush=True)


if __name__=="__main__":
    main()
