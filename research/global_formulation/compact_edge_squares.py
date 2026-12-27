"""Incidence of one edge, one length and one diagonal in the common square matrix."""
from collections import defaultdict
from fractions import Fraction as Q

from . import compact_distances as d, compact_wall_flow as flow
from .compact_wall_transport import retain
from .compact_wall_flow import out, dot
from .compact_distances import Model, Row, O, Z, root

DESCRIPTION="research/global_formulation/compact_edge_squares.md"
TESTS=tuple(Q(k,8) for k in range(1,9))


def edge(p,k,m,X,T,Y,W,A,low,high,psd):
    """low and high enclose the same integral of x squared."""
    r=m-2*Y
    cap=2*Y+2*(X-W)-low
    p.ge("edge_square_order_"+k,A-low)
    p.ge("edge_square_range_"+k,high-low)
    p.ge("edge_square_gap_"+k,2*(T-X)+high-A)
    p.ge("edge_square_nonnegative_"+k,cap)
    for j,q in enumerate(TESTS):
        end=k+"_"+str(j)
        p.ge("edge_square_mean_"+end,high-2*q*X+q*q*m)
        p.ge("edge_square_left_"+end,high-4*q*Y+q*q*A)
        p.ge("edge_square_right_"+end,cap-2*q*(T-W)+q*q*r)
    if psd:
        p.psd("edge_square_variance_"+k,[[m,X],[X,high]])
        p.psd("edge_square_product_"+k,[[A,2*Y],[2*Y,high]])
        p.psd("edge_square_reverse_"+k,[[r,T-W],[T-W,cap]])


def opening(p,k,m,scale,tilt,extra,A,T,Zi,dotted,finite,c0,c1,M):
    """All quantities except M,c0,c1 are linear observations."""
    assert 0<c0<=c1<=1 and M>=1
    low,high=tilt
    p.ge("opening_side_"+k,c1*m+M*(m-dotted)-scale-low)
    p.ge("opening_other_"+k,scale+high-c0*finite)
    p.ge("opening_scale_"+k,c1*scale+M*M*(m-dotted)-m-extra+A)
    a=out(root(1-c1*c1),False)
    p.ge("opening_time_"+k,(1+a)*T-a*dotted-A)
    # At the rounded left endpoint the value is >= a.
    slope=out((1/root(1+c1*c1,True)-a)/(1-a),False)
    assert 0<=a<1 and 0<=slope<=1
    p.ge("opening_distance_"+k,Zi-slope*T-a*(1-slope)*dotted+slope*(m-dotted))


def energy(C,A,I,hi):
    return sum((out(C[i][j][hi],hi)*A[i][j] for i in I for j in I if C[i][j][hi]),Row())


def square(C,A,i,hi):
    den=C[i][i][int(not hi)]
    I=[j for j in range(len(A)) if C[i][j][hi]]
    return sum((out(C[i][j][hi]*C[i][k][hi]/den,hi)*A[j][k] for j in I for k in I),Row())


def add(p,records,psd):
    vars=p.V
    n=p.n
    parts=defaultdict(Row)
    counts=defaultdict(Row)
    bounds={}
    stats={}
    for name,rec in sorted(records.items()):
        tag="flow_"+name.replace(":","_")+"_"
        b,C,table,_,_,_=flow.read_table(rec,n)
        m=vars[tag+"mass"]
        I=range(n)
        A=[[vars[tag+f"square_{min(i,j)}_{max(i,j)}"] for j in I] for i in I]
        for label,order in flow.components(name):
            counts[label]+=m
            for side in (False,True):
                parts[label,"energy",side]+=energy(C,A,[i for i,j in order],side)
            for i,j in order:
                k=f"{label}_{j}"
                h,H=C[i][i]
                assert H>=h>0
                lo,hi=bounds.get(k,(O,Z))
                bounds[k]=min(lo,out(1/root(H,True),False)),max(hi,min(O,out(1/root(h),True)))
                for side in (False,True):
                    parts[k,"square",side]+=square(C,A,i,side)
                for mask,dotted in table:
                    if (1<<i)&mask:
                        parts[k,"event",dotted]+=vars[tag+f"wall_{mask}_{dotted}_mass"]
        stats[name]=len(table)
    for label,count in sorted(counts.items()):
        D=label[0],int(label[1:])
        N,E=vars["N_"+label],vars["E_"+label]
        missing=N-count
        p.ge("edge_energy_min_"+label,E-parts[label,"energy",False])
        p.ge("edge_energy_max_"+label,parts[label,"energy",True]+missing-E)
        mu=min(map(min,d.correlations(D)[0]))
        M=d.up(root((1 if n==D[1] else 2)/(mu*mu),True))
        graph=d.data.graph(*D)
        for i in range(D[1]):
            k=f"{label}_{i}"
            X,T,Y,W,Zi=[vars[t+"_"+k] for t in "XTYWZ"]
            scale=vars["wall_scale_"+k]
            A=vars[f"time_product_{k}_{i}"]
            extra=vars[f"normal_product_{k}_{i}"]
            low=parts[k,"square",False]
            high=parts[k,"square",True]+missing
            edge(p,k,N,X,T,Y,W,A,low,high,psd)
            c0,c1=bounds[k]
            def cost(j,side):
                ratio=bounds[f"{label}_{j}"][int(not side)]
                assert ratio>0
                a=Q(1,2)
                if D[0]=="B" and max(i,j)==D[1]-1:
                    a=root(a,side)
                if D==("I",2):
                    a=O if side else (1+root(5))/4
                return out(a/ratio,side)
            tilt=tuple(sum((cost(j,side)*vars[f"transverse_{k}_{j}"] for j in graph[i]),Row())
                       for side in (False,True))
            opening(p,k,N,scale,tilt,extra,A,T,Zi,parts[k,"event",1],parts[k,"event",0],c0,c1,M)
    return dict(frames=stats,axes=len(bounds),components=len(counts))


def build(parent,n,psd,records):
    p=retain(parent,n)
    stats=add(p,records,psd)
    P=p.export(parent["metadata"]["uniform_strengthening_level"]+1)
    P["metadata"]["actual_polytope_lift"]=DESCRIPTION
    assert P["variables"]==parent["variables"]
    return P,dict(**stats,new_rows=len(p.B)-len(parent["blocks"]))


def controls(fixture,conic,psd):
    """Rational lifts within 2^-42 of the measured H8 edge data."""
    case=fixture.radius(fixture.example())
    field,_,dot0,walls,G,vertices,rays,norms,actual=case
    outlist=[]
    grid=1<<54
    def lower(x):
        assert x.sign()>=0
        l,r=0,grid
        while (x*grid**2-r*r).sign()>0:
            r*=2
        while r>l+1:
            v=(l+r)//2
            if (x*grid**2-v*v).sign()>=0:
                l=v
            else:
                r=v
        return Q(l,grid)
    for idx,(_,z,_,weight) in actual.items():
        V=vertices[idx]
        I=range(len(V))
        C=fixture.inverse([[G[i][j]/2 for j in V] for i in V],field)
        old=[dot0(z,walls[i]) for i in V]
        p=Model(8)
        point={}
        def put(k,x):
            point[k]=x
            return p.var(k)
        m=put("mass",O)
        openings=[]
        for i in I:
            j,=[j for j,v in enumerate(vertices) if j!=idx and set(V)-{V[i]}<set(v)]
            u,=set(vertices[j])-set(V)
            mixed=dot0(rays[idx],rays[j])
            r2=norms[idx]*norms[j]/(mixed*mixed)
            t2=1-r2
            a=sum(C[i][k]*old[k] for k in I)
            x2=a*a*norms[idx]/(2*weight*weight*C[i][i])
            raw=lower(x2)
            w=lower(t2)/(1+lower(r2))
            t=2*w/(1+w*w)
            x=max(w,min(raw,t))
            assert abs(raw-x)<Q(1,1<<44) and abs(t-lower(t2))<Q(1,1<<44)
            f=str(i)
            def add(label,y):
                return put(label+"_"+f,y)
            X,T,A,Y,W,S=[add(k,v) for k,v in zip("XTAYWS",[x,t,t*t,t*w/2,w,x*x],strict=True)]
            edge(p,f,m,X,T,Y,W,A,S,S,psd)
            beta=[-G[v][u]/2 for v in V]
            v=sum(C[i][j]*beta[j] for j in I)
            assert v.sign()>0 and beta[i].sign()>=0
            q=C[i][i]/(v*v)
            assert (q-r2).sign()>=0
            ell=max(lower(q),1-t*w)
            assert abs(ell-lower(q))<Q(1,1<<44)
            c=lower(field(1)/C[i][i])
            g=lower(beta[i]*beta[i])
            tilt=max(Z,c-g*ell)
            assert abs(tilt-(c-g*ell))<Q(1,1<<44)
            disjoint=int((beta[i]-1).sign()>0)
            assert (beta[i]-1).sign()!=0
            h=lower(t2/(t2+q))
            var=add("tilt",tilt)
            opening(p,f,m,add("ell",ell),(var,var),add("extra",ell**2+t*t-1),A,T,add("z",h),
                    disjoint*m,(1-disjoint)*m,max(Q(1,1<<36),c-Q(1,1<<36)),min(O,c+Q(1,1<<36)),Q(32))
            openings.append(disjoint)
        assert 0<sum(openings)<8
        P=p.export(1)
        receipt=conic.check_point(P,point)
        outlist.append(dict(vertex=idx,rows=len(P["blocks"]),dotted=sum(openings),
                            candidate=receipt["candidate_sha256"]))
    return outlist
