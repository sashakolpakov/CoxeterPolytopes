"""Certify graded Coxeter chains on the entire one-skeleton of the compact P8 facet."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb,ctx

from check_conway_nine_edge_cover import gaps
from check_conway_nine_intersecting_caps import BASE,P8,PARENT,frame,stack,normalized
from solve_compact_distance_lp import ROOT,inherited_lock


def minimum(a,b,l,r):
    """Lower bound for a cosh(t)+b sinh(t) on [l,r], where the function is positive."""
    lo=a*l.cosh()+b*l.sinh()
    hi=a*r.cosh()+b*r.sinh()
    if a*l.sinh()+b*l.cosh()>0:
        return lo.lower()
    if a*r.sinh()+b*r.cosh()<0:
        return hi.lower()
    norm=a*a-b*b
    if norm>0:
        return norm.sqrt().lower()
    return (min(lo.lower(),hi.lower())/((r-l)/2).cosh()).lower()


def dimensions(gap,n):
    l,left,fl,hl=gap[0]
    r,right,fr,hr=gap[1]
    def positions(t):
        ki=(1+t*t).sqrt()
        ke=(1+16*t*t).sqrt()
        end_l=fl+(ke/hl).acosh()
        end_r=fr-(ke/hr).acosh()
        join=(ke*ki).acosh()
        step=(ki*ki).acosh()
        return end_l,end_r,join,step
    def residual(t):
        x,y,j,d=positions(t)
        return y-x-2*j-(n-3)*d
    hi=arb(1)
    while not residual(hi)<0:
        hi*=2
    lo=arb(0)
    for _ in range(100):
        mid=(lo+hi)/2
        z=residual(mid)
        if z>0: lo=mid
        elif z<0: hi=mid
        else: break
    assert lo>0 and residual(lo)>0 and residual(hi)<0
    t=lo.union(hi)
    x,y,j,d=positions(t)
    Re,Ri=(4*t).asinh(),t.asinh()
    assert x-Re<l and y+Re>r and Re+Ri>j and 2*Ri>d
    assert x>l and y<r
    # All nonconsecutive centers have distance greater than the sum of
    # their radii. Each adjacent orthogonal separation exceeds BOTH radii.
    assert j>Re and j>Ri and d>Ri
    assert (y-x)>2*Re
    return t,x,y,j,d,Re


def fit(spec,n,aw):
    edge,gap,A,B=spec["edge"],spec["gap"],spec["A"],spec["B"]
    l,left,_,_=gap[0]
    r,right,_,_=gap[1]
    first,last=left+12,right+12
    t,x,y,j,d,Re=dimensions(gap,n)
    s=arb(2).sqrt()/t
    b=(s*s+2).sqrt()
    se=s/4
    be=(se*se+2).sqrt()
    worst=arb(-10**80)
    for k in range(60):
        if k in edge["support"]:
            assert A[0,k].contains(0) and B[0,k].contains(0) and aw[0,k].contains(0)
            continue
        if k==11:
            assert -be*arb(2).sqrt()<-2 and -b*arb(2).sqrt()<-2
            continue
        for tail,contact in ((x,first),(y,last)):
            p=se*(A[0,k]*tail.cosh()+B[0,k]*tail.sinh())-be*aw[0,k]
            if k==contact:
                assert p.contains(0)
            elif p < -2:
                worst=max(worst,p.upper())
            else:
                return None
        # All equal-radius middle centers belong to this single segment.
        lower=minimum(-A[0,k],-B[0,k],x+j,y-j)
        p=-s*lower-b*aw[0,k]
        if not p<-2:
            return None
        worst=max(worst,p.upper())
    return dict(n=n,sinh_inner_radius=str(t),first=str(x),end_join=str(j),middle_step=str(d),
                largest_nonorthogonal_original_upper=str(worst)),Re


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--max-power",default=18,type=int)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    ctx.prec=192
    g,verts,points,a,walls,_,_=frame()
    gw=g*stack(walls).transpose()
    aw=a*gw
    dot=lambda p,q:(p*g*q.transpose())[0,0]
    specs=[]
    edges=0
    for i,j in combinations(range(41),2):
        support=set(verts[i])&set(verts[j])
        if len(support)!=7:continue
        edges+=1
        p,q=points[i],points[j]
        C=-dot(p,q)
        length=C.acosh()
        u=(q-C*p)/(C*C-1).sqrt()
        A,B=p*gw,u*gw
        intervals,reason=gaps([(A[0,k]/aw[0,k],B[0,k]/aw[0,k]) for k in range(12,60)],length)
        assert reason is None, (i,j,reason)
        for gap in intervals:
            l,r=gap[0][0],gap[1][0]
            assert l>0 and l<r and r<length
            dist={k:(minimum(-A[0,k],-B[0,k],l,r)/arb(2).sqrt()).asinh().lower()
                  for k in range(11) if k not in support}
            assert all(v>0 for v in dist.values())
            specs.append(dict(edge=dict(indices=[i,j],support=support),gap=gap,A=A,B=B,dist=dist))
    assert edges==164
    # For two different edges, some supporting mirror contains one edge
    # and is a positive distance from the entire closed gap on the other.
    distances={}
    for i,j in combinations(range(len(specs)),2):
        p,q=specs[i],specs[j]
        si,sj=p["edge"]["support"],q["edge"]["support"]
        if si==sj:
            v=max(p["gap"][0][0]-q["gap"][1][0],q["gap"][0][0]-p["gap"][1][0])
        else:
            v=max([q["dist"][k] for k in si-sj]+[p["dist"][k] for k in sj-si])
        assert v>0
        distances[i,j]=v
    point=normalized(points[0]+points[1]+points[2],g)
    xp=(point-a)*gw
    assert all(xp[0,i]<0 for i in range(12,60))
    pp=point*gw
    escapegap=[max(((-pp[0,k]/arb(2).sqrt()).asinh().lower() for k in spec["edge"]["support"]))
               for spec in specs]
    assert all(d>0 for d in escapegap)
    records={}
    last_block=[]
    for power in range(2,args.max_power+1):
        n=2**power
        new={}
        for i,spec in enumerate(specs):
            if i in records:continue
            got=fit(spec,n,aw)
            if got is not None:
                rec,radius=got
                # Assign each gap less than half its nearest separation;
                # no inter-chain overlap is then possible.
                limit=min([d/2 for pair,d in distances.items() if i in pair]+[escapegap[i]])
                if radius<limit:
                    rec.update(edge=spec["edge"]["indices"],boundary=[spec["gap"][k][1]+12 for k in (0,1)],
                        certified_max_radius=str(radius),separation_limit=str(limit))
                    new[i]=rec
        records.update(new)
        last_block=[i for i in range(len(specs)) if i not in records]
        if not last_block:break
    sources=[Path(__file__),BASE,P8,PARENT,Path(__file__).with_name("check_conway_nine_intersecting_caps.py"),
             Path(__file__).with_name("check_conway_nine_edge_cover.py")]
    doc=dict(total_edges=edges,total_open_intervals=len(specs),certified_chains=records,
        uncovered_interval_indices=last_block,
        added_walls=sum(v["n"] for v in records.values()),
        remaining_ideal_ray=dict(unit_vertex_sum=[0,1,2],minimum_distance_to_installed_segments=str(min(escapegap))),
        sources={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(doc,indent=2)+"\n")
    print("Certified",len(records),"of",len(specs),"intervals across",edges,"edges; inserted",doc["added_walls"],
          "remaining gaps",last_block,flush=True)


if __name__=="__main__":
    main()
