"""Conditional moments of a whole edge interval and the scale of its closing wall."""
from fractions import Fraction as Q
from math import comb
from collections import defaultdict, Counter
import gzip
import hashlib
from itertools import combinations
from .compact_distances import O,Z,Row,Model,root
from .compact_wall_flow import ROOT,components,out,read_table
from . import conic

DESCRIPTION="research/global_formulation/compact_edge_measure.md"
RES=1<<16
UNIT=1<<36


def lo(x):
    return out(x,False,RES)


def hi(x):
    return out(x,True,RES)


def plane(x,y):
    assert 0<=x<=y
    return lo(x),hi(y)


def half(t,up):
    return out(t/(1+root(1-t*t,not up)),up,RES)


def contents(rec):
    packed=(ROOT/rec["path"]).read_bytes()
    assert hashlib.sha256(packed).hexdigest()==rec["sha256"]
    raw=gzip.decompress(packed)
    assert hashlib.sha256(raw).hexdigest()==rec["raw_sha256"]
    return iter(raw.splitlines())


def read(rec,n):
    """Check every record against the ungrouped set of closing words."""
    lines=contents(rec)
    assert list(map(int,next(lines).split()))[::2]==[n,UNIT]
    C=[]
    for i in range(n):
        r=list(map(int,next(lines).split()))
        assert len(r)==2*n
        C.append([Q(r[2*i+q],UNIT) for q in range(2)])
    ids={}
    assert int(next(lines))==rec["active"]
    for _ in range(rec["active"]):
        j,mask,contact,dotted,obs=map(int,next(lines).split())
        E=list(map(int,next(lines).split()))
        U=list(map(int,next(lines).split()))
        assert len(E)==len(U)==2*n
        t=list(map(int,next(lines).split()))
        next(lines)
        for i in range(n):
            if mask&(1<<i):
                assert (j,i) not in ids
                ids[j,i]=mask,dotted,obs,t[2*i:2*i+2],E,U
    assert next(lines,None) is None
    info=rec["observations"]
    assert len(ids)==info["count"]
    lines=contents(info)
    assert list(map(int,next(lines).split()))==[n,UNIT]
    for line in lines:
        j,i,m,d,g,label,x,y,a,b,h,k,*f=map(int,line.split())
        M,D,G,T,E,U=ids.pop((j,i))
        assert (M,D,G,T)==(m,d,g,[x,y])
        assert len(f)==4*n and 0<=x<=y<=UNIT and 0<=a<=b and 0<=h<=k<=UNIT
        xi=plane(Q(max(0,U[2*i]),UNIT),Q(min(UNIT,U[2*i+1]),UNIT))
        e=[(max(0,E[2*j]),min(UNIT,E[2*j+1])) for j in range(n)]
        lower=sum(max(0,f[4*j+2])*l for j,(l,u) in enumerate(e))
        upper=sum(max(0,f[4*j+3])*u for j,(l,u) in enumerate(e))
        z=plane(Q(lower,UNIT**2),min(O,Q(upper,UNIT**2),
                root((1-Q(h,UNIT)**2)*(1-xi[0]**2),True)))
        k1=min(Q(k,UNIT),O if n==8 else Q(11,20))
        # The perpendicular part is retained at the new vertex.
        yield i,m,d,g,label,[(Q(x,UNIT),Q(y,UNIT)),(Q(a,UNIT),Q(b,UNIT)),
                             (Q(h,UNIT),Q(k,UNIT)),xi,z,(Z,hi(k1))],f,C
    assert not ids


def unify(old,new):
    if old is None:
        return new
    return [(min(x,u),max(y,v)) for (x,y),(u,v) in zip(old,new,strict=True)]


def compile_events(records,n,mode=0,example=False):
    grouped={}
    counts=Counter()
    observed={}
    for name,rec in sorted(records.items()):
        if example:
            order=[("E8",list(enumerate([6,5,0,1,2,3,4,7] if int(name)==32 else [4,3,2,1,0,5,6,7])))]
        else:
            order=list(components(name))
        flip={i:(D,j) for D,perm in order for i,j in perm}
        assert set(flip)==set(range(n))
        for axis,mask,dotted,known,label,bounds,p,C in read(rec,n):
            D,i=flip[axis]
            profile=[0]*int(D[1:])
            native=0
            foreign=False
            q=[None]*len(profile)
            for j in range(n):
                left,right,c1,c2=p[4*j:4*j+4]
                if flip[j][0]!=D:
                    foreign=foreign or right>0
                    continue
                t=flip[j][1]
                if mask&(1<<j):
                    native|=1<<t
                if right:
                    profile[t]=2 if left*2>UNIT else 1
                a,b=C[j]
                q[t]=plane(Q(max(0,c1),UNIT)/root(b,True),Q(max(0,c2),UNIT)/root(a))
            assert all(q) and profile[i]==0 and native&(1<<i)
            key=(D,i,dotted)
            detail=(tuple(profile),int(foreign),native)
            choices=(detail,detail[:2],(tuple(int(x>0) for x in profile),int(foreign)),(sum(profile)>0,foreign),())
            tag=key+choices[mode]
            grouped[tag]=unify(grouped.get(tag),bounds+q)
            counts[tag]+=1
            if known>=0:
                assert example
                if i in observed:
                    assert observed[i][0]==tag
                observed[i]=(tag,axis,known)
    return grouped,counts,observed


def powers(w):
    return [w**j/(1+w*w)**2 for j in range(6)]


def evaluate(z):
    return z[0]+2*z[2]+z[4],2*(z[1]+z[3]),z[1]+2*z[3]+z[5],z[2]+z[4],4*z[2]


def bernstein(a,b,h):
    """Coefficients of w^h on [a,b] in the Bernstein basis of degree five."""
    return [sum((Q(comb(h,j)*comb(k,j),comb(5,j))*a**(h-j)*(b-a)**j
                 for j in range(min(h,k)+1)),Z) for k in range(6)]


def packet(p,tag,domain,psd,values=None,observed=None):
    (lt,ut),(d,D),(l,u),(x0,x1),(z0,z1),(_,fc),*projection=domain
    a,b=half(lt,False),half(ut,True)
    d,D=plane(d,D)
    l,u=plane(l,u)
    assert 0<=l<=u<=1 and 0<=a<=b<=1
    def take(k,x):
        if values is not None:
            values[tag+k]=x
        return p.var(tag+k)
    def ge(k,row):
        if row:
            p.ge(tag+k,row)
    if observed:
        w,L,x,v=observed
        assert a<=w<=b and d<=L<=D and L>0
        assert l*L<=reverse(w)<=u*L
    else:
        w=a
        L=x=v=Z
    m0=O if observed else Z
    if a==b:
        mass=take("point",m0)
        ge("point_mass",mass)
        z=[x*mass for x in powers(a)]
    else:
        y=(w-a)/(b-a)
        coords=[]
        for j in range(6):
            value=m0*comb(5,j)*y**j*(1-y)**(5-j)/(1+w*w)**2
            f=take(f"b{j}",value)
            coords.append(f)
            ge(f"positive_{j}",f)
        z=[sum((v*c for v,c in zip(coords,bernstein(a,b,j),strict=True)),Row()) for j in range(6)]
        if psd:
            for h,c,s in (("from",a,O),("to",b,-O)):
                p.psd(tag+h,[[s*(z[i+j+1]-c*z[i+j]) for j in range(3)] for i in range(3)])
    m,T,W,Y,A=evaluate(z)
    r=m-2*Y
    B=take("scale",L)
    C=take("square",L*L)
    ge("scale_lower",B-d*m)
    ge("scale_upper",D*m-B)
    ge("scale_chord",(d+D)*B-d*D*m-C)
    ge("scale_tangent",C-(d+D)*B+(d+D)**2*m/4)
    if psd:
        p.psd(tag+"wall",[[m,B],[B,C]])
    ge("sech_lower",r-l*B)
    ge("sech_upper",u*B-r)
    ge("sech_square_lower",m-A-l*l*C)
    ge("sech_square_upper",u*u*C-m+A)
    X=take("axial",x)
    H=take("tilt",L*v)
    S=take("axial_square",x*x)
    ge("axial_lo",X-x0*m)
    ge("axial_hi",x1*m-X)
    ge("tilt_lo",H-z0*B)
    ge("tilt_hi",z1*B-H)
    ge("half",X-W)
    ge("inside",T-X-H)
    ge("closing",fc*B-(T-X-H))
    ge("axial_chord",(x0+x1)*X-x0*x1*m-S)
    ge("axial_tangent",S-(x0+x1)*X+(x0+x1)**2*m/4)
    ge("axial_order",A-S)
    # The perspective of the common edge interval survives conditioning.
    q=(a+b)/2
    ge("half_tangent",S-2*q*W+q*q*m)
    residual=C-m+A
    ge("residual",residual)
    ge("tilt_direction",m-S+4*residual-4*H)
    ge("reverse",2*Y+2*(X-W)-S-2*q*(T-W)+q*q*r)
    if psd:
        p.psd(tag+"height",[[m,X],[X,S]])
        p.psd(tag+"perpendicular",[[m-S,H],[H,residual]])
        p.psd(tag+"product",[[A,2*Y],[2*Y,S]])
        p.psd(tag+"both",[[r,T-W],[T-W,2*Y+2*(X-W)-S]])
    # The reverse unit dual has height y = (t - x)/r. Disintegrate
    # w = (w-y) + (z/r) + (t-x-z)/r. No reciprocal enters a row.
    t=2*w/(1+w*w)
    J=take("reverse_height",(t-x)/reverse(w) if observed else Z)
    K=take("retained_height",L*v/reverse(w) if observed else Z)
    U=take("reverse_sine",t*(t-x)/reverse(w) if observed else Z)
    V=take("retained_sine",t*L*v/reverse(w) if observed else Z)
    ge("retained_min",u*K-z0*m)
    ge("retained_max",z1*m-l*K)
    ge("opposite_max",fc*m-l*(J-K))
    end=r+U
    def arc(name,D,R,P):
        ge(name+"_positive",D)
        ge(name+"_chord",(1-a*b)*R+(a+b)*P-(1+a*b)*D)
        # Inner products with the two circle endpoints and midpoint.
        for j,h in enumerate(sorted({a,q,b})):
            ge(name+"_tangent_"+str(j),(1+h*h)*D-(1-h*h)*R-2*h*P)
        if psd:
            p.psd(tag+name+"_circle",[[D+R,P],[P,D-R]])
    arc("left",W-J,X-W,2*Y-U)
    arc("retained",K,H,V)
    arc("new",J-K,T-X-H,U-V)
    # h_end^2 - y^2 = 1 - x^2, y <= w <= x.
    second=Q(1+b*b,2)*U
    ge("reverse_reserve",S+end-m)
    ge("reserve_tangent",S+end-m-2*q*J+q*q*m)
    ge("reverse_tangent",m-S+second-2*end+m)
    if psd:
        p.psd(tag+"reverse_moment",[[m,J],[J,S+end-m]])
        p.psd(tag+"next_moment",[[m,end],[end,m-S+second]])
    return (m,T,W,Y,A,B,C,z[3],X,H,S,J,K,end),projection


def reverse(w):
    return (1-w*w)/(1+w*w)


def collect(p,groups,psd,values=None,actual=None,ends=None):
    from . import compact_endpoint_reach as reach
    sums=defaultdict(Row)
    for j,(tag,domain) in enumerate(sorted(groups.items())):
        D,i,dotted=tag[:3]
        terms,coef=packet(p,f"edge_mass_{j}_",domain,psd,values,actual and actual.get(tag))
        m,T,W,Y,A,B,C,third,X,H,S,J,K,end=terms
        if ends is not None:
            reach.register_endpoints(ends,D,i,tag,terms,domain)
        sums[D,i,"dotted",dotted]+=m
        sums[D,i,"axial",dotted]+=X
        sums[D,i,"square_x",dotted]+=S
        if len(tag)==6:
            mask=tag[-1]
            sums[D,i,"native",dotted,mask]+=m
            sums[D,i,"native_x",dotted,mask]+=X
        for label,row in zip(("total","T","W","Y","A","scale","square","third","X","H","S","J","K","end"),terms,strict=True):
            sums[D,i,label]+=row
        for k,(left,right) in enumerate(coef):
            if k!=i:
                sums[D,i,k,0]+=left*B
                sums[D,i,k,1]+=right*B
    return sums


def controls(rec,idx,fixture,psd,mode):
    field,data,dot,walls,G,vertices,rays,norms,star=fixture.radius(fixture.example())
    assert idx in star
    n=8
    groups,counts,seen=compile_events({str(idx):rec},n,mode,True)
    V=vertices[idx]
    C=fixture.inverse([[G[i][j]/2 for j in V] for i in V],field)
    grid=1<<62
    def down(x):
        assert x.sign()>=0
        a,b=0,grid
        while (x*grid**2-b*b).sign()>0:
            b*=2
        while b>a+1:
            y=(a+b)//2
            if (x*grid**2-y*y).sign()>=0:
                a=y
            else:
                b=y
        return Q(a,grid)
    _,centre,_,weight=star[idx]
    base=norms[idx]/(2*weight*weight)
    f=[-dot(centre,walls[j]) for j in V]
    assert len(f)==n
    for a,old in zip(f,map(int,rec['input'].split()[28:36]),strict=True):
        assert a.sign()>0 and Q(old,UNIT)<=down(a*a*base)<=Q(old+1,UNIT)
    inputs={}
    link={}
    for i in range(n):
        key,j,id0=seen[i]
        k,=[h for h,y in enumerate(vertices) if h!=idx and set(V)-{V[j]}<set(y)]
        c,=set(vertices[k])-set(V)
        A=dot(rays[idx],rays[k])
        r2=norms[idx]*norms[k]/(A*A)
        w=down(1-r2)/(1+down(r2))
        beta=[-G[b][c]/2 for b in V]
        A0=[sum(x*y for x,y in zip(row,beta,strict=True)) for row in C]
        L2=C[j][j]/(A0[j]*A0[j])
        t,l,h,xi,zi,fc,*b=groups[key]
        scale=down(L2)
        k0,k1=plane(*h)
        if k0==k1:
            assert r2==k0*k0*L2
            scale=reverse(w)/k0
        else:
            scale=min(reverse(w)/k0 if k0 else O+scale,max(scale,reverse(w)/k1))
        assert abs(scale-down(L2))<Q(1,1<<44)
        assert (r2-L2*h[0]**2).sign()>=0 and (L2*h[1]**2-r2).sign()>=0
        assert (L2-l[0]**2).sign()>=0 and (l[1]**2-L2).sign()>=0
        assert (1-r2-t[0]**2).sign()>=0 and (t[1]**2-1+r2).sign()>=0
        # All old heights share the strict centre used in the table.
        y=sum((u*v for u,v in zip(f,C[j],strict=True)),field(0))
        x2=y*y*base/C[j][j]
        assert ((1+x2)*(1+x2)*r2-(1-x2)*(1-x2)).sign()>=0
        x=down(x2)
        if k in star:
            assert (1+x2)*(1+x2)*r2==(1-x2)*(1-x2)
            x=w
        hdot=sum(((A0[s]-C[j][s]*A0[j]/C[j][j])*f[s] for s in range(n)),field(0))
        assert hdot.sign()>=0
        v=down(hdot*hdot*base)
        assert xi[0]<=x<=xi[1] and zi[0]<=v<=zi[1]
        inputs[key]=w,scale,x,v
        for l,(_,u,_) in seen.items():
            if l==i:
                continue
            d=A0[u]-C[j][u]*A0[j]/C[j][j]
            v2=d*d/C[u][u]
            assert d.sign()>=0
            assert (v2-b[l][0]**2).sign()>=0 and (b[l][1]**2-v2).sign()>=0
            link[i,l]=b[l],scale
    p=Model(8)
    values={}
    from . import compact_endpoint_reach as reach
    ends=defaultdict(Row)
    sums=collect(p,groups,psd,values,inputs,ends)
    for tag,(w,L,x,v) in inputs.items():
        D,i,b=tag[:3]
        t=2*w/(1+w*w)
        Y=(t-x)/reverse(w)
        targets=(*evaluate(powers(w)),L,L*L,powers(w)[3],x,L*v,x*x,Y,L*v/reverse(w),reverse(w)+t*Y)
        assert targets[-1]**2-Y*Y==1-x*x
        assert targets[:5]==(1,2*w/(1+w*w),w,(1-reverse(w))/2,(2*w/(1+w*w))**2)
        for k,x in zip(("total","T","W","Y","A","scale","square","third","X","H","S","J","K","end"),targets,strict=True):
            assert conic.value(sums[D,i,k],values)==x,(idx,i,k,conic.value(sums[D,i,k],values),x)
        assert conic.value(sums[D,i,"dotted",b],values)==1
        for l in seen:
            if i!=l:
                for u in (0,1):
                    assert conic.value(sums[D,i,l,u],values)==link[i,l][0][u]*L
    A=reach.diagram("E8")
    links=data["coxeter_relations"]
    order=[seen[i][1] for i in range(8)]
    assert A==tuple(tuple(links[V[i]][V[j]] for j in order) for i in order)
    heights=[down(f[i]*f[i]*base) for i in order]
    def constant(q):
        return Row(conic.form(q))
    f0=[constant(x) for x in heights]
    M=[[constant(a*b) for a in heights] for b in heights]
    digest=reach.apply_component(p,"E8",constant(O),f0,M,ends,psd,values,True)
    P=p.export(1)
    checked=conic.check_point(P,values)
    return dict(vertex=idx,profiles=sum(counts.values()),groups=len(groups),measured_axes=len(seen),reach=digest,
                candidate_sha256=checked["candidate_sha256"],blocks=len(checked["blocks"]))


def attach(p,source,groups,psd,reference):
    """Disintegrate the old scale, tangent and residual moments."""
    from .compact_edge_squares import square
    from . import compact_endpoint_reach as reach
    v=p.V
    total=defaultdict(Row)
    wall=defaultdict(Row)
    native=defaultdict(Row)
    axial=defaultdict(Row)
    axis2=defaultdict(Row)
    n=p.n
    detailed=all(len(tag)==6 for tag in groups)
    all_frames=Row()
    for name,rec in sorted(source.items()):
        tag="flow_"+name.replace(":","_")+"_"
        m=v[tag+"mass"]
        all_frames+=m
        _,C,classes,_,_,_=read_table(rec,p.n)
        M=[[v[tag+f"square_{min(j,k)}_{max(j,k)}"] for k in range(n)] for j in range(n)]
        for D,order in components(name):
            if reach.eligible(D):
                # The finite frame compiler numbers exceptional diagrams
                # along their long arm. The LP starts E at the branch.
                G=reach.diagram(D)
                lower=reach.inverse(G,False)
                upper=reach.inverse(G,True)
                for j,i in order:
                    for l,k in order:
                        a,b=C[j][l]
                        assert a<=upper[i][k] and lower[i][k]<=b,(name,j,l,i,k)
            total[D]+=m
            for j,i in order:
                ell=[root(C[j][j][0]),root(C[j][j][1],True)]
                for high in (False,True):
                    axis2[D,i,high]+=square(C,M,j,high)
                for mask,d in classes:
                    if mask&(1<<j):
                        prefix=tag+f"wall_{mask}_{d}_"
                        w=v[prefix+"mass"]
                        wall[D,i,d]+=w
                        a=sum(1<<s for b,s in order if mask&(1<<b))
                        native[D,i,d,a]+=w
                        for high in (False,True):
                            row=sum((out(C[j][k][high]/ell[not high],high)*v[prefix+f"height_{k}"]
                                     for k in range(n) if C[j][k][high]),Row())
                            axial[D,i,d,high]+=row
                            if detailed:
                                axial[D,i,d,high,a]+=row
    gap=1-all_frames
    values={}
    ends=defaultdict(Row)
    sums=collect(p,groups,psd,values,ends=ends)
    def real(k):
        return v[k]-reference[k]*gap
    def between(label,row,low,high):
        if row-low:
            p.ge(label+"_lo",row-low)
        if high-row:
            p.ge(label+"_hi",high-row)
    if detailed:
        ids=set(native)
        ids.update((D,i,d,a) for D,i,d,_,_,a in groups)
        for D,i,d,a in sorted(ids):
            lab=f"packet_mask_{D}_{i}_{d}_{a}"
            expr=native[D,i,d,a]-sums[D,i,"native",d,a]
            if expr:
                p.zero(lab,expr)
            between(lab+"_axial",sums[D,i,"native_x",d,a],
                    axial[D,i,d,False,a],axial[D,i,d,True,a])
    for D in sorted(total):
        p.zero("packet_count_"+D,real("N_"+D)-total[D])
        for i in range(int(D[1:])):
            label=f"{D}_{i}"
            tag="packet_"+label+"_"
            for flag in (0,1):
                row=wall[D,i,flag]-sums[D,i,"dotted",flag]
                if row:
                    p.zero(tag+f"wall_{flag}",row)
                if not detailed:
                    between(tag+f"conditional_{flag}",sums[D,i,"axial",flag],
                            axial[D,i,flag,False],axial[D,i,flag,True])
            between(tag+"axial_square",sums[D,i,"S"],axis2[D,i,False],axis2[D,i,True])
            p.zero(tag+"tilt",real("centre_transverse_"+label)-sums[D,i,"H"])
            for key in ("T","W","Y","X"):
                p.zero(tag+key,real(key+"_"+label)-sums[D,i,key])
            if "angle_third_"+label in v:
                p.zero(tag+"third",real("angle_third_"+label)-sums[D,i,"third"])
            A=real(f"time_product_{label}_{i}")
            p.zero(tag+"time_square",A-sums[D,i,"A"])
            p.zero(tag+"scale",real("wall_scale_"+label)-sums[D,i,"scale"])
            p.zero(tag+"scale_square",real(f"normal_product_{label}_{i}")+total[D]-A-sums[D,i,"square"])
            for j in range(int(D[1:])):
                if i==j:
                    continue
                B=real(f"transverse_{label}_{j}")
                p.ge(tag+f"residual_low_{j}",B-sums[D,i,j,0])
                p.ge(tag+f"residual_hi_{j}",sums[D,i,j,1]-B)
    stats=reach.attach(p,source,ends,psd,values)
    return values,stats
