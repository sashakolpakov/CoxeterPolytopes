"""A uniform necessary row from actual neighbours of one transverse maximum."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

from . import compact_diameter_pair as pair

NOTE="research/global_formulation/compact_transverse_neighbour_cut.md"
BONDS={(0,1),(1,2),(2,3),(3,4),(3,5)}
SCALES={3:2,4:1,5:1}
RADIUS=Q(1,5)
EPS=Q(1,1000)
A0=Q(10001,20000)
R0=Q(1,10000)


def moments(types):
    def reverse(k):
        if k=="a": return "b"
        if k=="b": return "a"
        if isinstance(k,str) and k[0] in "xy":
            return ("y" if k[0]=="x" else "x")+k[1:]
        return k
    def order(k):
        return (0,k) if isinstance(k,int) else (1,k)
    tag="_".join(types).replace(":","_")
    def name(s,t):
        ij=tuple(sorted((s,t),key=order))
        if types[0]==types[1]:
            flip=tuple(sorted((reverse(s),reverse(t)),key=order))
            ij=min((ij,flip),key=lambda v:tuple(map(order,v)))
        prefix="diameter_"+tag if all(isinstance(v,int) for v in ij) else "tubemark_"+tag+"_m"
        return prefix+"_"+str(ij[0])+"_"+str(ij[1])
    return name


def terms():
    t={"x4":Q(1,2),"y4":Q(1,2)}
    yield RADIUS,{0:-Q(1,6),**t}
    for k,v in (("a",A0),("b",A0),(1,R0)):
        yield EPS,{0:-v,k:Q(1)}
    for i,j in combinations(range(9),2):
        yield Q(1,10),{0:-Q(int((i,j) in BONDS),2),f"c{i}_{j}":Q(1)}
    for i,scale in SCALES.items():
        for v in ("x","y"):
            linear={name:-scale*a for name,a in t.items()}
            linear[v+str(i)]=1+linear.get(v+str(i),0)
            yield EPS,linear


def build(registered):
    blocks=[]
    allowed=set(registered["variables"])
    for types in combinations_with_replacement(pair.TYPES,2):
        m=moments(types)
        expr=defaultdict(Q,{m(0,0):-1})
        for rad,row in terms():
            for i,a in row.items():
                for j,b in row.items():
                    expr[m(i,j)]+=a*b/(rad*rad)
        e={k:v for k,v in expr.items() if v}
        assert set(e)<=allowed
        blocks.append(dict(name="transverse_neighbour_"+("_".join(types).replace(":","_"))+"_D6_fork",entries=[[e]]))
    return blocks


def analytic_control():
    # Exact outward enclosures on the entire open ellipsoid sliced by t.
    low,high=A0-EPS,A0+EPS
    rmax=R0+EPS
    upper_t=Q(1,6)+RADIUS
    cuts=110
    worst={}
    for axis,diag,threshold in ((3,8,Q(3,4)),(4,3,Q(2,3)),(5,3,Q(2,3))):
        maxratio=Q(0)
        for j in range(cuts):
            lo=max(Q(0),SCALES[axis]*upper_t*j/cuts-EPS)
            hi=SCALES[axis]*upper_t*(j+1)/cuts+EPS
            num=4*high*hi
            den=2*diag*(low*low-rmax*high*high)+2*(lo*lo-rmax*hi*hi)
            assert den>0
            ratio=diag*num*num/(den*den)
            assert ratio<threshold,(axis,j,ratio,threshold)
            maxratio=max(maxratio,ratio)
        worst[str(axis)]=dict(squared_cap_upper=maxratio,squared_edge_cosine=threshold)
    # On D4, a single attached tip must have cos^2(pi/m)>1/2.
    # Then m>=5; the length-five path at the other fork tip is indefinite.
    # cos^2(pi/5)=(3+sqrt(5))/8>5/8, since sqrt(5)>2.
    assert Q(5,16)-Q(1,2)*Q(5,8)==0
    return dict(t_slices=cuts,upper_t=upper_t,cap_bounds=worst,
                D4_inverse_diagonal=[2,4,2,2],path_determinant_at_cosine_square_5_over_8=0)


def h8_control():
    import check_compact_wall_example as fixture
    field,_,dot,walls,gram,vertices,rays,norms,_=fixture.example()
    p,q=32,33
    P,Q=rays[p],rays[q]
    pp,pq,qq=dot(P,P),dot(P,Q),dot(Q,Q)
    det=pp*qq-pq*pq
    def transverse(x,y):
        xp,xq=dot(x,P),dot(x,Q)
        yp,yq=dot(y,P),dot(y,Q)
        return dot(x,y)-(qq*xp*yp-pq*(xq*yp+xp*yq)+pp*xq*yq)/det
    levels=[transverse(x,x)/h for x,h in zip(rays,norms)]
    mark=0
    for i,t in enumerate(levels):
        if (t-levels[mark]).sign()>0:
            mark=i
    v=rays[mark]
    assert levels[mark].sign()>0
    tests=[]
    for j,w in enumerate(rays):
        if len(set(vertices[mark])&set(vertices[j]))!=7:
            continue
        k=-dot(w,v)/norms[mark]
        d=[b-k*a for a,b in zip(v,w)]
        nd=dot(d,d)
        assert nd.sign()>0 and dot(v,d)==0
        linear=2*k*transverse(v,d)+transverse(d,d)+nd*levels[mark]
        assert linear==-norms[j]*(levels[mark]-levels[j]) and linear.sign()<=0
        # The strict derivative also distinguishes a true adjacent vertex.
        assert transverse(v,d).sign()<0
        tests.append(dict(neighbour=j,scaled_comparison_slack=(-linear).encoded()))
    assert len(tests)==8
    return dict(diameter=[p,q],farthest_vertex=mark,edge_rows=tests)
