"""Compare both pure dotted leaves using the two verified prefix budgets."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
import json
import os
from pathlib import Path

import check_compact_d9_prism as prism
from check_compact_wall_scope import ROOT,digest
from solve_compact_distance_lp import inherited_lock


def run(lower,upper,step,depth,energy,section):
    from flint import arb as R, fmpq, ctx
    ctx.prec=128
    def q(a,b=1):
        return R(fmpq(a,b))
    rt2,rt8=R(2).sqrt(), R(8).sqrt()
    cap=q(42,100)
    half=q(1,2)
    budgets=(q(energy,10000),q(section-energy,10000),q(10000-section,10000))
    freq=Counter()
    @lru_cache(None)
    def cosine(n):
        return R.cos_pi_fmpq(fmpq(1,n))
    def possible(a):
        if a<0:
            return False
        if not a>0:
            return True
        for j in range(3,21):
            if a<cosine(j):
                return False
            if not a>cosine(j):
                return True
        return True

    def support(c,e=0,z=0,j=0,beta=0):
        # Coefficients c on 1..8, plus e on 8, z on 9 and beta on 1..j.
        w=[c+beta if i<j else c for i in range(8)]
        w[7]=w[7]+e
        w.append(z)
        price=R(0)
        prev=q(1,1000000)
        for block,budget in zip((w[:2],w[2:5],w[5:]),budgets,strict=True):
            square=sum(v*v for v in block)
            r=(square.upper()/budget).sqrt().upper()
            if not r>prev:
                r=prev
            price+=(r*budget+square/r)/2
            prev=r
        return price

    def box(l,r,u,v):
        y=q(l,1000000).union(q(r,1000000))
        w=q(u,1000000).union(q(v,1000000))
        a,b=1/y,1/w
        f,g=(q(9,2)-y*y).sqrt(),(q(9,2)-w*w).sqrt()
        d=a*b*(f*g-q(7,2))
        # F(T8+T9) bounded using the original wall heights.
        pair=a*f+b*g-support(2*(a+b)/rt8,z=(a-b)/rt2)
        if pair>2*cap:
            return "wall"
        if not possible(d):
            return "angle"
        if not d>1:
            if d>cosine(4) and pair>q(35,100):
                if d<1 or pair*pair>2*(d-1):
                    return "ridge"
            return None
        D=d*d-1
        sd=D.sqrt()
        if pair*pair>2*(d-1) and pair>0:
            return "feet"
        x,z=(f+g)/4,(f-g)/rt2
        h=x*x+z*z-1
        if not h>0:
            return None
        k=1/h.sqrt()
        P=[k*(x/4+z/rt2),k*(x/4-z/rt2)]
        if not all(p>0 for p in P):
            return None
        # At either foot all extra walls cost at least 1/(2 sqrt D)
        # when there is no perpendicular bridge.
        FU=k*(1-support(x/rt8,z=z))
        mean=pair*(d+1)/(2*sd)
        sine=half/sd
        if not (1+sine*sine).sqrt()*mean+sine*FU>1:
            return None
        surviving=0
        for j,order in ((0,2),(1,3),(2,3),(3,3),(5,3),(6,3),(7,3),(1,4),(7,4)):
            beta=cosine(order) if j else R(0)
            A=(1-beta*beta*j*(8-j)/4).sqrt()
            contacts=[A*p-j*beta/8 for p in P]
            if any(not possible(t) for t in contacts):
                continue
            if A*k-support(A*k*x/rt8-rt2*beta*j/8,z=A*k*z,j=j,beta=rt2*beta)>cap:
                continue
            if not j:
                return None
            # V is the common direction releasing n7.
            surviving+=1
            B=j*beta/R(28).sqrt()
            L=(A*A+B*B).sqrt()
            J=B*k/L
            K=A/(L*R(56).sqrt())
            def endpoint(t):
                if not t>q(708,1000) or not t<1:
                    return False
                for da,db in ((d*a,b),(a,d*b)):
                    # Lower bound on F(E)-t X using one support on the sum.
                    c=2*(da+db)/(sd*rt8)+t*(K-J*x/rt8)
                    zz=(da-db)/(rt2*sd)-t*J*z
                    loss=support(c,e=-8*t*K,z=zz)
                    if not (da*f+db*g)/sd-t*J-loss>(1-t*t).sqrt():
                        return False
                return True
            if not endpoint((1/d).sqrt()) or not endpoint(((d+1)/(4*d-2)).sqrt()):
                return None
            # If only one end touches the closer, either m is heavy or
            # the residual contains an attachment, except in the pure m=1/2 case.
            limit=q(9,4) if j in (1,6) and order==3 else R(3)
            if not endpoint(d/(1+limit*D).sqrt()):
                return None
            # Last case. Both old-leaf contacts must be spectral.
            vals=[(A*R(7).sqrt()/4+B*p)/L for p in P]
            scale=(1+half*half/D).sqrt()
            for m,n in ((d,1),(1,d)):
                if possible(a*m/(2*D)-scale*vals[0]) and possible(b*n/(2*D)-scale*vals[1]):
                    return None
        return "rays" if surviving else "bridge"

    def check(l,r,u,v,k):
        kind=box(l,r,u,v)
        if kind:
            freq[kind]+=1
            return True
        if not k:
            return False
        i,j=(l+r)//2,(u+v)//2
        return all(check(*s,*t,k-1) for s in ((l,i),(i,r)) for t in ((u,j),(j,v)))

    intervals=list(range(lower,upper,step))
    matrix=[]
    for i,a in enumerate(intervals):
        row=[]
        for j,b in enumerate(intervals):
            row.append(matrix[j][i] if j<i else int(check(1000*a,1000*(a+step),
                       1000*b,1000*(b+step),depth)))
        matrix.append("".join(map(str,row)))
        if i%10==0:
            print(a,matrix[-1],flush=True)
    squares=[]
    for i,a in enumerate(intervals):
        end=i
        while end<len(matrix) and all(matrix[j][end]=="1" for j in range(i,end+1)):
            end+=1
        if end>i and (not squares or intervals[end-1]+step>squares[-1][1]):
            squares.append([a,intervals[end-1]+step])
    return dict(lower=lower,upper=upper,step=step,depth=depth,denominator=1000,
                region_covered=matrix,complete_squares=squares,successful_subboxes=dict(freq),
                covered_cells=sum(s.count("1") for s in matrix),total_cells=len(matrix)**2)


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    inherited_lock()
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--range",type=int,nargs=4,default=(610,810,2,3))
    args=parser.parse_args()
    dest=args.out.resolve()
    assert dest.parent==ROOT/"results" and not dest.exists()
    a,b,step,depth=args.range
    assert 500<=a<b<=950 and 1<=step<=5 and (b-a)%step==0 and 0<=depth<=6
    folder=ROOT/"results/compact_nine_prism_20261227"
    frozen,plans,b5,pins=prism.section.inputs()
    history=prism.read(folder/"result.json")
    assert history["input_sha256"]==frozen
    for key,h in history["source_sha256"].items():
        assert digest(ROOT/key)==h
        pins[key]=h
    files=[Path(__file__).resolve(),folder/"result.json",prism.DOC/"compact_d9_leaf_pair.md",
           prism.DOC/"compact_d9_pure_leaf_chord.md",prism.DOC/"compact_d9_four_envelope.md"]
    for key in ("B5_9100","D9_2T59001"):
        face=key.startswith("B5")
        info=history["results"][key]
        log=folder/(key+".stdout")
        assert info["log_sha256"]==digest(log)
        files.append(log)
        region=plans["four"]+("" if face else ",2T59001")
        assert info["region"]==region
        checked=(prism.section.checked_log(log.read_text(),region,9100,8900) if face else
                 prism.reg.check_log(log.read_text(),"D9",region,9100))
        assert checked["status"]=="REGION_COVERED" and all(info[k]==v for k,v in checked.items())
    for file in files:
        pins[str(file.relative_to(ROOT))]=digest(file)
    data=run(a,b,step,depth,5900,9100)
    assert all(digest(ROOT/k)==h for k,h in pins.items())
    with dest.open("x") as f:
        json.dump(dict(status="ORDER_FOUR_PURE_LEAF_GRID",source_sha256=pins,
                       independent_author_review="pending",accepted_bounds_changed=False,**data),f,indent=2)
    print("covered",data["covered_cells"],data["total_cells"],data["complete_squares"],flush=True)

if __name__=="__main__":
    main()
