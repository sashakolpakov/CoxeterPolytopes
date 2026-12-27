"""Bridge the regular uncovered intervals on the P8 one-skeleton by orthogonal chains."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx

from check_conway_nine_intersecting_caps import BASE,P8,PARENT,frame,normalized,stack
from solve_compact_distance_lp import ROOT,inherited_lock


def gaps(cap_data,length):
    intervals=[]
    for j,(A,B) in enumerate(cap_data):
        f=(-B/A).atanh()
        h=(A*A-B*B).sqrt()
        assert h>0
        if h>1:
            continue
        if not h<1:
            if f<0 or f>length:
                continue
            return [],"possible tangency"
        rad=(1/h).acosh()
        l,r=f-rad,f+rad
        if r<0 or l>length:
            continue
        intervals.append((l,r,j,f,h))
    intervals.sort(key=lambda x:float(x[0].mid()))
    current=None
    missing=[]
    for l,r,j,f,h in intervals:
        if current is None:
            if not l<0:
                return [],"left endpoint"
            current=(r,j,f,h)
            continue
        prev=current[0]
        if l>prev:
            missing.append((current,(l,j,f,h)))
            current=(r,j,f,h)
        elif l<prev:
            if r>prev:
                current=(r,j,f,h)
            elif not r<prev:
                return [],"tied right boundaries"
        else:
            return [],"touching intervals"
    if current is None or not current[0]>length:
        return [],"right endpoint"
    return missing,None


def wall_chain(gap,n):
    (t0,left,fl,hl),(t1,right,fr,hr)=gap
    def steps(k):
        return fl+(k/hl).acosh(),fr-(k/hr).acosh(),(k*k).acosh()
    def residual(k):
        l,r,step=steps(k)
        return r-l-(n-1)*step
    lo,hi=arb(1),arb(2)
    while not residual(hi)<0:
        hi*=2
    for _ in range(92):
        mid=(lo+hi)/2
        val=residual(mid)
        if val>0: lo=mid
        elif val<0: hi=mid
        else: break
    assert lo>1 and residual(lo)>0 and residual(hi)<0
    k=lo.union(hi)
    l,r,step=steps(k)
    radius=k.acosh()
    assert l-radius<t0 and r+radius>t1 and (n==1 or 2*radius>step)
    s=(2/(k*k-1)).sqrt()
    return s,s*k,l,step


def fit(gap,n,edge,points_matrix,slope_matrix,alpha_matrix):
    s,b,l,step=wall_chain(gap,n)
    left,right=gap[0][1]+12,gap[1][1]+12
    ts=[]
    for idx in range(n):
        t=l+idx*step
        c,sn=t.cosh(),t.sinh()
        prods=s*(c*points_matrix+sn*slope_matrix)-b*alpha_matrix
        for j in range(prods.ncols()):
            if j in edge["support"] or (j==left and idx==0) or (j==right and idx==n-1):
                assert prods[0,j].contains(0)
            elif not prods[0,j] < -2:
                return None
        ts.append((c,sn))
    v,u,a=edge["v"],edge["u"],edge["a"]
    rows=[s*(c*v+sn*u)-b*a for c,sn in ts]
    # For nonconsecutive equal inner caps, cosh(2*step)>1+4/s²;
    # subsequent distances only increase.
    if n>2:
        assert 2-s*s*((2*step).cosh()-1) < -2
    return stack(rows),dict(s=str(s),first=str(l),step=str(step),n=n)


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--max-length",type=int,default=64)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    ctx.prec=160
    g,verts,points,a,walls,_,_=frame()
    g60=g*stack(walls).transpose()
    aw=a*g60
    vwall=stack(points)*g60
    dot=lambda v,w:(v*g*w.transpose())[0,0]
    specs=[]
    analytic=[]
    failed=[]
    edges=0
    for i,j in combinations(range(41),2):
        support=sorted(set(verts[i])&set(verts[j]))
        if len(support)!=7:continue
        edges+=1
        p,q=points[i],points[j]
        C=-dot(p,q)
        length=C.acosh()
        tangent=(q-C*p)/(C*C-1).sqrt()
        A=p*g60; U=tangent*g60
        cap_data=[(A[0,h]/aw[0,h],U[0,h]/aw[0,h]) for h in range(12,60)]
        gap_list,reason=gaps(cap_data,length)
        if reason:
            failed.append(dict(edge=[i,j],reason=reason))
            continue
        for gap in gap_list:
            edge=dict(support=support,v=p,u=tangent,a=a)
            slopes=[-aw[0,x[1]+12]*(1-x[3]*x[3]).sqrt() for x in gap]
            analytic.append(dict(edge=[i,j],left=str(gap[0][0]),right=str(gap[1][0]),
                                 boundary=[gap[0][1]+12,gap[1][1]+12],slopes=[str(x) for x in slopes]))
            specs.append((edge,gap,A,U))
    assert edges==164
    # Shrink colliding chains together. Across distinct edge gaps a true
    # strictly negative distance bound exists when their closed arcs are disjoint.
    counts=[1]*len(specs)
    fits={}
    excluded=[]
    while True:
        larger=set()
        for idx,(edge,gap,A,U) in enumerate(specs):
            if idx not in fits and idx not in excluded:
                got=fit(gap,counts[idx],edge,A,U,aw)
                if got is None:
                    larger.add(idx)
                else:
                    fits[idx]=got
        if not larger:
            for i,j in combinations(sorted(fits),2):
                m=fits[i][0]*g*fits[j][0].transpose()
                if any(not m[r,c]<-2 for r in range(m.nrows()) for c in range(m.ncols())):
                    larger.update((i,j))
        if not larger:break
        for idx in larger:
            fits.pop(idx,None)
            counts[idx]*=2
            if counts[idx]>args.max_length:
                excluded.append(idx)
    remaining=None
    for indices in combinations(range(41),3):
        p=normalized(sum((points[j] for j in indices[1:]),points[indices[0]]),g)
        x=p-a
        vals=x*g60
        if any(not vals[0,k]<0 for k in range(12,60)):continue
        if all(all(z[0,h]<0 for h in range(z.ncols())) for z in
               (x*g*matrix.transpose() for matrix,meta in fits.values())):
            remaining=list(indices);break
    files=[Path(__file__),P8,BASE,PARENT,Path(__file__).with_name("check_conway_nine_intersecting_caps.py")]
    record=dict(edges=edges,classification_failures=failed,intervals=analytic,excluded_intervals=excluded,
                installed={str(i):meta for i,(m,meta) in fits.items()},new_walls=sum(meta["n"] for m,meta in fits.values()),
                all_edges_covered=not failed and not excluded,remaining_ideal_probe=remaining,
                sources={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in files})
    out.write_text(json.dumps(record,indent=2)+"\n")
    print("Edges",edges,"gaps",len(specs),"failed",failed,"excluded",excluded,"walls",record["new_walls"],
          "escape",remaining,flush=True)


if __name__=="__main__":
    main()
