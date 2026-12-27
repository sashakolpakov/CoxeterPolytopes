"""Eliminate the products of X and the two tangents using shifted squares."""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
from .compact_wall_flow import components,read_table,out
from .compact_distances import Row, O,Z,root
from . import conic

DESCRIPTION="research/global_formulation/compact_edge_intervals.md"
GRID=1<<22
SHIFT=1<<14


def cached(p,record,n):
    """Reuse one decoded input on the same constructed instance."""
    if not hasattr(p,"wall_tables"):
        p.wall_tables={}
    key=n,record["path"],record["sha256"],record["raw_sha256"]
    if key not in p.wall_tables:
        p.wall_tables[key]=read_table(record,n)
    return p.wall_tables[key]


def approx(x):
    return out(x+Q(1,2*SHIFT),False,SHIFT)


def product(C,A,i,j,up):
    den=root(C[i][i][1-up]*C[j][j][1-up],not up)
    assert den>0
    use=range(len(C))
    return sum((out(C[i][u][up]*C[j][v][up]/den,up,GRID)*A[u][v]
                for u in use for v in use if C[i][u][up] and C[j][v][up]),Row())


def multiply(pair,c):
    return pair[int(c>0)]*c


def single(tag,m,x,S,T,W,Y,A,c,a,q):
    # The origin of the row is 4c*(t-x)*(x-w)+square+r*(w-q)^2.
    left=multiply(S,4*c*(c-1))+A+(6-8*c)*Y
    b=2*c*x-T-W
    e=W-T
    h=m-2*Y
    row=left+2*a*b+a*a*m+2*q*e+q*q*h
    return row,[[left,b,e],[b,m,Row()],[e,Row(),h]]


def one(p,tag,m,x,S,T,W,Y,A,psd,seed):
    # Fixed slopes also apply in components absent from a proposed point.
    for k,c in enumerate((Q(1,4),Q(1,2),Q(3,4))):
        a=2*(1-c)*Q(3,4)
        q=Q(2,3)
        row,M=single(tag,m,x,S,T,W,Y,A,c,a,q)
        p.ge(tag+f"_linear_{k}",row)
        if psd:
            p.psd(tag+f"_matrix_{k}",M)
    def val(a):
        return conic.value(a,seed)
    if val(m)<=0:
        return
    mass=val(m)
    y,t,w,u=map(val,[Y,T,W,x])
    s=val(S[0])
    r=mass-2*y
    q=approx((t-w)/r) if r>0 else Q(1,2)
    den=2*(mass*s-u*u)
    c=approx((mass*(s+2*y)-u*(t+w))/den) if den>0 else Q(1,2)
    c=max(Q(1,SHIFT),min(c,Q(1)))
    a=approx((t+w-2*c*u)/mass)
    row,M=single(tag,m,x,S,T,W,Y,A,c,a,q)
    if val(row)<0:
        p.ge(tag+"_optimized",row)
        if psd:
            p.psd(tag+"_optimized_matrix",M)


def tangent(t):
    assert 0<=t<1
    d=(1+t*t)**2/(2*(1-t*t))
    e=2*t**3/(1-t*t)
    return d,e


def price(m,x,y,S,R,B,t,u,A,D,E,first,second,params):
    # First and second are rational lower tangency points for the half tangent.
    q,r=tangent(first),tangent(second)
    d,b=q
    e,g=r
    v=(1+d)*t
    w=(1+e)*u
    nv=(1+d)**2*A
    nw=(1+e)**2*D
    cross=(1+d)*(1+e)*E
    row=-d*A-e*D+b*(t-x)+g*(u-y)
    a0=a1=-O
    ab=Z
    for sign,(c,h) in zip((1,-1),params,strict=True):
        assert c>0
        a0+=c/2
        a1+=c/2
        ab+=sign*c
        row+=(h/2)*(x+sign*y)
        row+=(1/(8*c))*(nv+nw+2*sign*cross-2*h*(v+sign*w)+h*h*m)
    return row+multiply(S,a0)+multiply(R,a1)+multiply(B,ab)


def fit(m,x,y,S,R,B,t,u,A,D,E,first,second,seed):
    def val(a):
        return conic.value(a,seed)/mass
    mass=conic.value(m,seed)
    assert mass>0
    a,b=(1+tangent(w)[0] for w in (first,second))
    params=[]
    for sign in (1,-1):
        v=a*val(t)+sign*b*val(u)
        w=val(x)+sign*val(y)
        s=val(S[0])+val(R[0])+2*sign*val(B[0])-w*w
        r=a*a*val(A)+b*b*val(D)+2*sign*a*b*val(E)-v*v
        c=approx(root(r/s)/2) if min(s,r)>0 else Q(1,32)
        c=max(Q(1,SHIFT),min(Q(64),c))
        params.append((c,approx(v-2*c*w)))
    return params


def add(p,records,psd,seed):
    n=p.n
    I=range(n)
    stats=dict(frames=len(records),axes=0,pairs=0,fitted=0,ranked=0)
    sums=defaultdict(Row)
    for name,rec in sorted(records.items()):
        tag="flow_"+name.replace(":","_")+"_"
        _,C,_,_,_,_=cached(p,rec,n)
        A=[[p.V[tag+f"square_{min(i,j)}_{max(i,j)}"] for j in I] for i in I]
        for label,order in components(name):
            sums[label]+=p.V[tag+"mass"]
            stats["ranked"]+=1
            for (i,a),(j,b) in combinations_with_replacement(order,2):
                for side in (0,1):
                    sums[label,min(a,b),max(a,b),side]+=product(C,A,i,j,side)
    for key in sorted(k for k in sums if type(k)==str):
        m=p.V["N_"+key]
        rem=m-sums[key]
        r=int(key[1:])
        fixed={}
        nodes=range(r)
        def square(i,j):
            return sums[key,i,j,0],sums[key,i,j,1]+rem
        def load(i):
            h=key+"_"+str(i)
            X,T,W,Y=[p.V[name+"_"+h] for name in ("X","T","W","Y")]
            A=p.V[f"time_product_{h}_{i}"]
            return X,square(i,i),T,W,Y,A
        data={i:load(i) for i in nodes}
        for i in nodes:
            stats["axes"]+=1
            one(p,f"interval_{key}_{i}",m,*data[i],psd,seed)
            mass=conic.value(m,seed)
            if mass>0:
                w=approx(conic.value(data[i][3],seed)/mass)
                if 0<=w<1:
                    fixed[i]=w
        for i,j in combinations(nodes,2):
            stats["pairs"]+=1
            x,S,t,_,_,A=data[i]
            y,R,u,_,_,D=data[j]
            B=square(i,j)
            E=p.V[f"time_product_{key}_{i}_{j}"]
            label=f"joint_interval_{key}_{i}_{j}"
            args=m,x,y,S,R,B,t,u,A,D,E
            # The same two orthogonal directions in every component.
            row=price(*args,Q(2,3),Q(2,3),((O,O),(Q(1,4),Z)))
            p.ge(label,row)
            if i in fixed and j in fixed:
                a,b=fixed[i],fixed[j]
                params=fit(*args,a,b,seed)
                row=price(*args,a,b,params)
                if conic.value(row,seed)<0:
                    p.ge(label+"_optimized",row)
                    stats["fitted"]+=1
    return stats


def controls(p,pt,prefix,samples,psd):
    """Check both expansions on measured data with rational half tangents."""
    start=len(p.B)
    def put(name,value):
        key=prefix+"_"+name
        pt[key]=value
        return p.var(key)
    m=put("mass",O)
    def squared(label,x):
        q=put(label,x*x)
        return q,q
    data=[]
    for i,(x,t,w) in enumerate(samples):
        key=prefix+"_"+str(i)
        assert w<=x<=t and t==2*w/(1+w*w)
        X=put(key+"x",x)
        W=put(key+"w",w)
        T=put(key+"t",t)
        Y=put(key+"y",t*w/2)
        A=put(key+"a",t*t)
        S=squared(key+"s",x)
        one(p,key,m,X,S,T,W,Y,A,psd,pt)
        for c,a,q in ((Q(2,7),Q(3,5),Q(1,5)),(Q(7,9),Q(-1,2),Q(5,6))):
            row,_=single(key,m,X,S,T,W,Y,A,c,a,q)
            val=4*c*(t-x)*(x-w)+(2*c*x-t-w+a)**2+(1-t*w)*(w-q)**2
            assert conic.value(row,pt)==val>=0
        data.append((X,S,T,A))
    for i,j in combinations(range(len(data)),2):
        x,t,w=samples[i]
        y,u,z=samples[j]
        a,b=approx(w/2),approx(z/2)
        X,S,T,A=data[i]
        Y,R,U,D=data[j]
        key=prefix+f"_{i}_{j}"
        B=put(key+"b",x*y)
        E=put(key+"e",t*u)
        params=[(Q(3,5),Q(4,7)),(Q(1,8),Q(-1,3))]
        row=price(m,X,Y,S,R,(B,B),T,U,A,D,E,a,b,params)
        d,e=tangent(a)
        f,g=tangent(b)
        val=(t-x)*(x-d*t+e)+(u-y)*(y-f*u+g)
        for s,(c,h) in zip((1,-1),params,strict=True):
            val+=(2*c*(x+s*y)-(1+d)*t-s*(1+f)*u+h)**2/(8*c)
        assert conic.value(row,pt)==val>=0
        p.ge(key+"_combined",row)
    return len(p.B)-start
