"""Compulsory probes of the eleven actual walls on the two D9 shared-wall labels."""
from dataclasses import dataclass
from fractions import Fraction
from flint import arb, fmpq

from . import compact_diameter_pair as pair
from .compact_nine_traces import trace_forms


@dataclass(frozen=True)
class Quad:
    """An element of Q(sqrt(d)); one ring is used per recursive traversal."""
    a: fmpq
    b: fmpq
    d: int

    def __add__(self,x):return Quad(self.a+x.a,self.b+x.b,self.d)
    def __neg__(self):return Quad(-self.a,-self.b,self.d)
    def __sub__(self,x):return self+-x
    def __mul__(self,x):
        return Quad(self.a*x.a+self.d*self.b*x.b,self.a*x.b+self.b*x.a,self.d)
    def __truediv__(self,x):
        norm=x.a*x.a-self.d*x.b*x.b
        return Quad((self.a*x.a-self.d*self.b*x.b)/norm,(self.b*x.a-self.a*x.b)/norm,self.d)
    def __bool__(self):return bool(self.a or self.b)
    def sign(self):
        if not self.b:return (self.a>0)-(self.a<0)
        if not self.a or self.a*self.b>0:return (self.b>0)-(self.b<0)
        n=self.a*self.a-self.d*self.b*self.b
        return ((n>0)-(n<0))*((self.a>0)-(self.a<0))
    def ball(self):return arb(self.a)+arb(self.d).sqrt()*arb(self.b)
    def key(self):return str(self.a),str(self.b)


def probes(label):
    """Return rows b+c.f>=0 with their marks and exact enumeration counts."""
    if label not in (4,5):raise ValueError("The shared wall has label four or five.")
    d=2 if label==4 else 5
    def v(a,b=0):
        return Quad(fmpq(str(a)),fmpq(str(b)),d)
    zero,one=v(0),v(1)
    def dot(x,y):
        return sum((a*b for a,b in zip(x,y,strict=True) if a and b),zero)
    g=v(0,Fraction(1,2)) if label==4 else v(Fraction(1,4),Fraction(1,4))
    D=v(4)*g*g+v(4)*g+v(Fraction(1,2))
    k=v(2)*g+one
    t1sq=k*k/(v(2)*D)
    C=[[v(x) for x in row] for row in trace_forms()[2]["D9"]]
    G=[[zero for _ in range(11)] for _ in range(11)]
    old=pair.metric("D9")
    for i in range(9):
        for j in range(9):G[i][j]=v(old[i][j])
    beta=[zero,g,v(Fraction(1,2)),*([zero]*6)]
    for i in range(9):
        G[10][i]=G[i][10]=-beta[i]
    G[9][0]=G[0][9]=-one
    G[9][9]=v(2)*(one-t1sq)
    G[10][10]=one
    Droot=D.ball().sqrt()
    times=[*([zero]*9),k,D]   # time coordinate, multiplied by sqrt(D)
    normals=[[(-one if i==j else zero) for j in range(9)] for i in range(9)]
    normals.extend([C[0], [dot(row,beta) for row in C]])
    for i in range(11):
        for j in range(i+1):
            # Independent original-coordinate Lorentz realization of the eleven-wall Gram.
            inter=dot(normals[i],[dot([v(x) for x in row],normals[j]) for row in old])
            assert inter-times[i]*times[j]/D==G[i][j]
    found={}
    stats=dict(elliptic_subsets=0,rank_nine_subsets=0,timelike_wall_projections=0,
               null_wall_projections=0,noncentral_probes=0)
    def keep(mark,ts,sp,norm):
        assert ts.sign()>0 and norm.sign()>0
        key=tuple((x/ts).key() for x in sp)
        if key not in found:
            scale=norm.ball().sqrt()
            t=ts.ball()/(Droot*scale)
            found[key]=dict(mark=mark,b=arb(1)-t,c=[x.ball()/scale for x in sp],vertex_supports=[])
        if mark["kind"]=="vertex":
            found[key]["vertex_supports"].append(mark["walls"])
    def project(ind,ws,extra):
        return [dot(ws,[normals[i][j] for i in ind])+extra[j] for j in range(9)]
    def visit(ind,inv):
        stats["elliptic_subsets"]+=1
        n=len(ind)
        if n==9:
            stats["rank_nine_subsets"]+=1
            ti=[times[i] for i in ind]
            coeff=[dot(row,ti) for row in inv]
            assert all(x.sign()>=0 for x in coeff)
            norm=D+dot(ti,coeff)
            keep(dict(kind="vertex",walls=list(ind)),norm,project(ind,coeff,[zero]*9),norm)
        for j in range(11):
            if j in ind:continue
            col=[-G[i][j] for i in ind]
            weights=[dot(row,col) for row in inv]
            assert all(x.sign()>=0 for x in weights)
            schur=G[j][j]-dot(col,weights)
            sign=schur.sign()
            if sign<0 and all(weights):
                stats["timelike_wall_projections"]+=1
                ts=times[j]+dot(weights,[times[i] for i in ind])
                keep(dict(kind="projected_wall",wall=j,onto=list(ind)),ts,project(ind,weights,normals[j]),-schur)
            if sign==0 and all(weights):
                stats["null_wall_projections"]+=1
            if sign<=0 or ind and j<ind[-1]:continue
            assert n<9
            ratio=[u/schur for u in weights]
            nxt=[[inv[a][b]+ratio[a]*weights[b] for b in range(n)]+[ratio[a]] for a in range(n)]
            nxt.append([*ratio,one/schur])
            visit((*ind,j),nxt)
    visit((),[])
    pkey=(zero.key(),)*9
    assert pkey in found and list(range(9)) in found[pkey]["vertex_supports"]
    found[pkey]["b"]=arb(0)
    found[pkey]["c"]=[arb(0)]*9
    stats["noncentral_probes"]=len(found)-1
    return list(found.values()),stats
