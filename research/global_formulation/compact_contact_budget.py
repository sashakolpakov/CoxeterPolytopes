"""Linear upper estimates for the excess scale of a closing wall."""
from fractions import Fraction as Q
from itertools import combinations
from collections import defaultdict
from functools import lru_cache
from .compact_contact_spectrum import (
    O,Z,Row,Model,root,ceil,floor,components,gauss,marginals,scope,
    data,inverse,time,reverse,WIDTHS,choices,cover)
from .compact_edge_intervals import cached
from . import conic

DESCRIPTION="research/global_formulation/compact_contact_budget.md"


def level(terms,a,b):
    """The nonnegative remainder with prescribed double roots."""
    m,T,W,Y,A=terms
    s,p=a+b,a*b
    assert 0<=a<b<1 and s>1-p
    t=2*(1-p)*s/(s*s-(1-p)**2)
    h=[p*p,-2*p*s,s*s+2*p,-2*s,O]
    c,d,e,f,g,j=[x+t*y for x,y in zip(h+[Z],[Z]+h,strict=True)]
    assert f==d+j
    return c*(m-Y-A/4)+d*T/2+e*A/4+g*(Y-A/4)+j*(W-T/2),t


@lru_cache(None)
def limits(D,i,n):
    """Necessary thresholds on r for a disjoint opening."""
    C,d,_,ratios,price=scope(D)
    other=[j for j in range(D[1]) if j!=i]
    small=min([O]+[ratios[i,j].l for j in other])
    assert small>0 and d[i].l>0
    M=ceil(2/(small*d[i].l))
    cap=ceil(1/d[i].l)
    def value(q,charge):
        return ceil(cap*root(max(Z,1-q),True)/(1+charge))
    simple={j:value(price[i,j].l/4,ratios[i,j].l/2) for j in other}
    heavy=[value(price[i,j].l/2,root(Q(1,2))*ratios[i,j].l) for j in other]
    many=[value((price[i,j].l+price[i,k].l)/4,(ratios[i,j].l+ratios[i,k].l)/2)
          for j,k in combinations(other,2)]
    foreign=[value(Q(1,4),Z)] if n>D[1] else []
    threshold=max([Z]+heavy+many+foreign)
    coeff={j:ceil(2-root(max(Z,4-price[i,j].h))) for j in other}
    return M,cap,simple,threshold,coeff


def bounds(terms,R,fit):
    """All outputs dominate 1_{r <= R}, except at r=R=0, excluded for an actual edge."""
    m,T,W,Y,A=terms
    if R<=0:
        return [("none",Row())]
    assert R<1
    w=floor(root((1-R)/(1+R)))
    candidates=[]
    for k,d in enumerate([O,(1+R)/2]):
        candidates.append((f"var{k}",(m-A-2*d*(m-2*Y)+d*d*m)/(d-R)**2))
    if fit:
        a,b=fit
        if b<w:
            Q0,t=level(terms,a,b)
            low=(w-a)**2*(w-b)**2*(1+t*w)/4
            assert low>0
            candidates.append(("poly",Q0/low))
    return candidates


def axis(p,D,i,record,scale,dotted,seed,forced=None):
    terms,ex,hi,lo=record
    m,T,W,Y,A=terms
    M,c,simple,R,coeff=limits(D,i,p.n)
    tag=f"budget_{D[0]}{D[1]}_{i}_"
    extra=scale-m+2*Y-sum((coeff[j]*hi[j] for j in coeff),Row())
    value=lambda a:conic.value(a,seed)
    fit=forced if forced else gauss(*(value(a) for a in (m,T,W,Y))) if value(m)>0 else ()
    def add(label,thr,charge):
        base=M*(m-dotted)-charge
        passed=0
        for name,a in bounds(terms,thr,fit):
            row=base+c*a
            if name=="var1" and not forced and value(row)>=0:
                continue
            p.ge(tag+label+"_"+name,row)
            passed+=1
        return passed
    nrows=add("excess",R,extra)
    nrows+=add("scale",max([R]+list(simple.values())),scale-m+2*Y)
    # On a disjoint opening, any active contact in the sum puts r below
    # its threshold. Each active b_j <= ell <= 1/d, and components on
    # deleting i carry at most one positive b_j each.
    for k,thr in enumerate(sorted(set(simple.values()))):
        subset=[j for j in simple if simple[j]<=thr]
        charge=sum((lo[j] for j in subset),Row())/min(len(subset),len(data.graph(*D)[i]))
        nrows+=add(f"support{k}",thr,charge)
    return nrows


def miss(terms,fit,delta):
    """Upper indicator of being outside the interval about the larger anchor."""
    m,T,W,Y,A=terms
    a,b=fit
    Q0,t=level(terms,a,b)
    cost=4*reverse(a)**2/(1+t*a)
    h=time(b)
    return 2*(A-2*h*T+h*h*m+cost*Q0/(delta*delta))/(h-time(a))**2


def paired(p,D,rows,dotted,seed,occurrence):
    label=D[0]+str(D[1])
    fit={}
    val=lambda a:conic.value(a,seed)
    for i,((m,T,W,Y,A),ex,upper,lower) in rows.items():
        if val(m)>0:
            opt=gauss(*(val(v) for v in (m,T,W,Y)))
            if opt and opt[1]<1:
                fit[i]=opt
    nrows=0
    for i,k in combinations(fit,2):
        u,v=fit[i][1],fit[k][1]
        best=None
        for delta in WIDTHS:
            if max(u,v)+delta>=1:
                continue
            hits,r,s=choices(D,i,k,u,v,delta)
            payment=[]
            score=[]
            for j,x in ((i,r),(k,s)):
                M,c,simple,R,coef=limits(D,j,p.n)
                prices={l:ceil(root(max(Z,4-scope(D)[4][j,l].l),True)/x)*b
                        for l,b in rows[j][2].items()}
                payment.append(prices)
                score.append({l:val(y) for l,y in prices.items()})
            take=cover(hits,*score)
            if take is None:
                continue
            total=sum((payment[g][l] for g,l in take),Row())
            for j,x in ((i,r),(k,s)):
                terms,ex,upper,lower=rows[j]
                total+=miss(terms,fit[j],delta)
                # In the long-edge comparison the small x range may
                # still permit extra contacts. Use the original excess then.
                R=limits(D,j,p.n)[3]
                if x>R:
                    total+=terms[0]-dotted[label,j]
                else:
                    total+=64*ex/x
            total-=occurrence
            z=val(total)
            if not best or z<best[0]:
                best=z,total,delta
        if best is not None and best[0]<0:
            p.ge(f"budget_pair_{label}_{i}_{k}",best[1])
            nrows+=1
    return nrows


def add(p,records,seed):
    dotted=defaultdict(Row)
    occurrence=defaultdict(Row)
    for name,record in sorted(records.items()):
        tag="flow_"+name.replace(":","_")+"_"
        _,_,table,_,_,_=cached(p,record,p.n)
        for label,order in components(name):
            if label[0] not in "ABDE" or int(label[1:])<=1:
                continue
            occurrence[label]+=p.V[tag+"mass"]
            for j,i in order:
                dotted[label,i]+=sum((p.V[tag+f"wall_{mask}_{d}_mass"] for mask,d in table
                                      if d and mask&(1<<j)),Row())
    count=0
    joint=0
    for label in sorted(set(k for k,i in dotted)):
        D=label[0],int(label[1:])
        rows=marginals(p,D)
        for i,data0 in rows.items():
            scale=p.V[f"wall_scale_{label}_{i}"]
            count+=axis(p,D,i,data0,scale,dotted[label,i],seed)
        joint+=paired(p,D,rows,dotted,seed,occurrence[label])
    return dict(axes=len(dotted),rows=count+joint,joint=joint)


def controls(fixture,conic,psd):
    """Evaluate the rows on the two measured E8 links, including shared exits."""
    F,_,dot,walls,gram,vertices,rays,norms,actual=fixture.radius(fixture.example())
    scale=1<<64
    def approx(x):
        assert x.sign()>=0
        a,b=0,scale
        while (x*scale**2-b*b).sign()>0:
            b*=2
        while b>a+1:
            t=(a+b)//2
            if (x*scale**2-t*t).sign()>=0:
                a=t
            else:
                b=t
        return Q(a,scale)

    results=[]
    D="E",8
    C=inverse(D)
    G=data.graph(*D)
    I=range(8)
    assert sorted(actual)==[32,33]
    for idx in actual:
        order=[2,3,4,5,6,1,0,7] if idx==32 else [4,3,2,1,0,5,6,7]
        V=[vertices[idx][j] for j in order]
        assert all(gram[V[i]][V[j]]==(2 if i==j else -int(j in G[i])) for i in I for j in I)
        p=Model(8)
        v={}
        def put(key,value):
            v[key]=value
            return p.var(key)
        mass=put("N_E8",O)
        dotted=[]
        W=[]
        calibration=[]
        for i in I:
            other,=[h for h,Z0 in enumerate(vertices) if h!=idx and set(V)-{V[i]}<set(Z0)]
            c,=set(vertices[other])-set(V)
            a=dot(rays[idx],rays[other])
            r2=norms[idx]*norms[other]/(a*a)
            w=approx(1-r2)/(1+approx(r2))
            W.append(w)
            beta=[-gram[j][c]/2 for j in V]
            dotted.append(put(f"disjoint_{i}",O if (beta[i]-1).sign()>0 else Z))
            vector=[sum(x*y for x,y in zip(row,beta,strict=True)) for row in C]
            assert vector[i].sign()>0
            ell=approx(F(C[i][i])/(vector[i]*vector[i]))
            for t,x in zip(("T","W","Y","wall_scale"),(time(w),w,w*time(w)/2,ell-Q(1,1<<39)),strict=True):
                put(f"{t}_E8_{i}",x)
            put(f"time_product_E8_{i}_{i}",time(w)**2)
            ell2=F(C[i][i])/(vector[i]*vector[i])
            h={j:approx(ell2*beta[j]*beta[j]) for j in I if i!=j}
            calibration.append(h)
            for j in I:
                if i==j:
                    continue
                rho=vector[j]/vector[i]-C[i][j]/C[i][i]
                assert rho.sign()>=0
                put(f"transverse_E8_{i}_{j}",approx(rho*rho*C[i][i]/C[j][j])+Q(1,1<<57))
        rows=marginals(p,D)
        total=0
        for i in I:
            # Bracket the contacts independently in the measurement. For
            # the row tests take conservative bounds in the proven directions.
            h=calibration[i]
            r,ex,upper,lower=rows[i]
            for j,x in h.items():
                assert conic.value(lower[j],v)<x+Q(1,1<<45)
                assert conic.value(upper[j],v)>x-Q(1,1<<45)
            rows[i]=r,ex,{j:(x+Q(1,scale))*mass for j,x in h.items()},{j:x*mass for j,x in h.items()}
            for fit in ((Q(1,3),Q(3,5)),(Q(2,3),Q(3,4))):
                # Distinguish the two sets of test rows at export.
                start=len(p.B)
                total+=axis(p,D,i,rows[i],p.V[f"wall_scale_E8_{i}"],dotted[i],v,fit)
                for row in p.B[start:]:
                    row["name"]+="_"+str(fit[0].numerator)
                poly,u=level(rows[i][0],*fit)
                w=W[i]
                assert conic.value(poly,v)==(w-fit[0])**2*(w-fit[1])**2*(1+u*w)/(1+w*w)**2
                for delta in WIDTHS:
                    z=conic.value(miss(rows[i][0],fit,delta),v)
                    assert z>=int(abs(w-fit[1])>=delta)
                    # Include verification at the larger root and near both sides.
                    for s in (fit[1]-delta,fit[1],fit[1]+delta):
                        t=time(s)
                        assert miss((O,t,s,t*s/2,t*t),fit,delta)>=int(abs(s-fit[1])>=delta)
        P=p.export(1)
        check=conic.check_point(P,v)
        results.append(dict(vertex=idx,charged=total,point=check["candidate_sha256"]))
    return results
