"""Replay the remaining interval branches with parabolic and first-closer checks."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
from math import isqrt
from pathlib import Path
import os
import sys

import check_compact_common_frames as basic
from check_compact_axis_residual_budget import ROOT,inherited_lock,read
from check_compact_common_frames import N,C,U,V,HEAVY,cross,adjacent,BANDS

INITIAL=ROOT/"results/compact9_common_frames1_20261226.json"


@lru_cache(maxsize=1)
def principal():
    from flint import fmpq_mat
    result=[]
    for n in range(1,10):
        for a in combinations(N,n):
            m=fmpq_mat([[2*int(i==j)-int(adjacent(i,j)) for i in a] for j in a])
            inv=2*m.inv()
            result.append((a,inv))
    return result


@lru_cache(maxsize=8000)
def affine(code):
    """Test the known part of a row using 0, simple and order-four entries."""
    active={i for i in N if code[i] in (1,2)}
    if not active:
        return False
    for subset,inv in principal():
        if (active.isdisjoint(subset) or any(code[j]<0 for j in subset)):
            continue
        indices=[l for l,j in enumerate(subset) if code[j]]
        weight=code[subset[indices[0]]]
        if all(code[subset[l]]==weight for l in indices):
            if weight*sum(inv[l,r] for l in indices for r in indices)==4:
                return True
    return False


def status(x,y):
    if y==0:
        return 0
    if x==y==U//2:
        return 1
    if HEAVY<=x<=y<=HEAVY+1:
        return 2
    return -1


def forbidden(base,incident,box,e,choice):
    code=[0]*10
    for j,_ in base:
        code[j]=1
    for key,j in incident:
        code[j]=choice if key==e else status(*box[key])
    return affine(tuple(code))


def is_possible_speed(l,r,z,w,m,n):
    # l,r bound the speed, z,w bound Z1, m,n bound the height, all times U.
    # Intersect with 0, simple, orders 4, 5, 6, and all magnitudes >= .9.
    bottom=l*m-U*w
    top=r*n-U*z
    left=isqrt(V-r*r)
    right=isqrt(V-l*l)+1
    if top<0:
        return False
    return top>=900000*left or any(a*left<=top and b*right>=bottom for a,b in BANDS[:5])


def zinterval(row):
    r=sum(t*(2 if j<=7 else 1) for j,t in row)
    return isqrt(r*r//2)


def extra_bounds(sides,box,cap):
    # hi and lo are outward bounds on twice the common d^2, in squared grid units.
    hi=cap*V
    lo=242*V
    layers=[]
    for A,shared,incident in sides:
        data=[]
        for i in A:
            low=shared[i]+tuple((j,box[e][0]) for e,j in incident[i] if box[e][0])
            high=shared[i]+tuple((j,box[e][1]) for e,j in incident[i] if box[e][1])
            h=basic.lower(low)
            sole1=not any(j!=1 for j,_ in low) and any(j==1 and x>U for j,x in high)
            if len(low)>=2 or any(2<=j<=7 for j,_ in low):
                h=max(h,1720000)
            elif not sole1:
                h=max(h,1390000)
            else:
                h=max(h,U)
            k=min(isqrt(max(0,(cross(high,high)-2*V)//2))+1,isqrt(cap*441*V//5000)+1)
            for e,j in incident[i]:
                x,y=box[e]
                if x>=HEAVY and y<=U:
                    k=min(k,isqrt((cap-10)*(V-x*x)//10)+1)
                    lo=max(lo,10*V+(10*V*h*h)//(V-x*x)) if x<U else cap*V+1
                if x>=U and (y*y-V)*cap<2*h*h*y*y//V:
                    return 'dotted_foot'
            if h>k:
                return 'sharp_ridge'
            data.append((i,low,high,h,k,sole1))
        v=tuple((i,h) for i,_,_,h,_,_ in data)
        w=tuple((i,k) for i,_,_,_,k,_ in data)
        q=cross(v,v)
        lo=max(lo,2*V+q)
        hi=min(hi,2*V+cross(w,w))
        if lo>hi:
            return 'shared_diameter'
        layers.append((data,v,w,q))
    for a,(data,v,w,q) in enumerate(layers):
        # W at the opposite end. Compute the first projection there using opposite heights.
        _,v2,w2,_=layers[1-a]
        h1=sum(C[1][i]*h for i,h in v2)
        k1=sum(C[1][i]*k for i,k in w2)
        xmin=isqrt(V*h1*h1//(C[1][1]*hi))
        xmax=isqrt(V*k1*k1//(C[1][1]*lo))+1
        tl=max(HEAVY,xmin)
        tu=isqrt(79*V//128)+1
        meet=xmin>tu-isqrt(2*V*(V-tu*tu)//hi)
        if meet:
            if not any(possible for _,_,_,_,_,possible in data):
                return 'first_wall_missing'
            tu=min(tu,xmax)
        checks=[]
        for i,low,high,h,k,sole1 in data:
            k=min(k,h+basic.increase(hi-2*V-q,sum(C[i][j]*x for j,x in v),C[i][i]))
            if h>k:
                return 'height_range'
            if sole1:
                if all(j==1 for j,x in high):
                    # Spatial directions agree, so this must be W itself.
                    tu=min(tu,xmax,isqrt(V*k*k//(V+k*k))+1)
                    tl=max(tl,isqrt(V*h*h//(V+h*h)))
                continue
            z=zinterval(low)
            tl=max(tl,z*U//k)
            checks.append((z,zinterval(high)+1,h,k))
        if tl>tu:
            return 'first_speed'
        for z,w0,h,k in checks:
            if not is_possible_speed(tl,tu,z,w0,h,k):
                return 'first_angle'
    return None


class Frames(basic.Frames):
    def bound(self,box):
        why=super().bound(box)
        if why:
            return why
        for A,shared,incident in self.sides:
            for i in A:
                for e,j in incident[i]:
                    x,y=box[e]
                    if x>HEAVY+1:
                        continue
                    for a,b,c in ((0,0,0),(U//2,U//2,1),(HEAVY,HEAVY+1,2)):
                        if x<=b and y>=a and (x>=a or y<=b) and forbidden(shared[i],incident[i],box,e,c):
                            if x>=a and y<=b:
                                return 'affine'
                            trimmed=basic.trim(b+1 if x>=a else x,a-1 if y<=b else y)
                            if trimmed is None:
                                return 'affine'
                            x,y=trimmed
                            box[e]=trimmed
        return extra_bounds(self.sides,box,self.cap)


def main():
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--nodes",type=int,default=30000)
    parser.add_argument("--width",type=int,default=5)
    args=parser.parse_args()
    out=args.out.resolve()
    assert out.parent==ROOT/"results" and not out.exists() and args.nodes>0 and 1<=args.width<=100
    assert gate.file_digest(INITIAL)=="ef8a65142776eb9961e9f36ea71114395b35d49ac7f71e8d5c2b8fd45d1bb985"
    first=read(INITIAL)
    ledger=ROOT/"results/compact9_pair_frames_run_20261226.json"
    log=read(ledger)
    assert first["twice_cosh_squared_upper"]==375 and sorted(first["requested_missing"])==[2,3,4]
    assert log["status"]=="PASS_BOUNDED_RESEARCH_CHECK" and log["checker_sha256"]==gate.file_digest(Path(basic.__file__))
    pins=dict(first["source_sha256"])
    for p in (INITIAL,ledger,Path(__file__).resolve(),ROOT/"research/global_formulation/compact_common_frames_refined.md"):
        pins[str(p.relative_to(ROOT))]=gate.file_digest(p)
    assert all(gate.file_digest(ROOT/name)==v for name,v in pins.items())
    total=0
    remaining=[]
    tests=[]
    for item in first["comparisons"]:
        counts=item["counts"]
        n=item["sizes"]
        assert len(item["remaining"])+counts["excluded"]==counts["identifications"]
        total+=counts["identifications"]
        for record in item["remaining"]:
            I,J=record["I"],record["J"]
            frame=Frames(tuple(I),tuple(J),{int(k):v for k,v in record["shared_map"].items()},375)
            passed=frame.run(args.nodes,args.width)
            key=dict(missing=n,I=I,J=J,shared_map=record["shared_map"])
            outcome=dict(**key,excluded=passed,statistics=dict(frame.stats),unresolved=frame.open)
            tests.append(outcome)
            if not passed:
                remaining.append(key)
            print(n,I,J,passed,frame.stats["nodes"],flush=True)
    assert total==5904 and len(tests)==11
    assert all(gate.file_digest(ROOT/name)==v for name,v in pins.items())
    conic.write_json(out,dict(status="ALL_IDENTIFICATIONS_EXCLUDED" if not remaining else "UNRESOLVED_IDENTIFICATIONS",
       source_sha256=pins,unit=U,twice_cosh_squared_upper=375,identifications=total,width=args.width,
       nodes_per_identification=args.nodes,comparisons=tests,remaining=remaining,
       scientific_model_changed=False,accepted_bounds_changed=False))


if __name__=="__main__":
    main()
