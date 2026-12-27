"""Rational verification of the uniform clipped mean, with no numerical optimization."""
from fractions import Fraction as Q
from . import compact_angular_tiny as tiny
from .compact_distances import O,Z,root
from .compact_angular_tiny import cosine
DESCRIPTION="research/global_formulation/compact_angular_mean.md"
LIMIT=Q(2,3)
A=Q(654508,10**6)
B=Q(654509,10**6)


def test():
    assert A<cosine(5)[0]**2<=cosine(5)[1]**2<B
    v,w=cosine(7)
    assert Q(81,100)<v*v<=w*w<Q(82,100)
    assert Q(4,3)/A<Q(204,100)
    report={}
    def line(name,numbers,terms,rank=None,untouched=None):
        assert len(terms)==len(numbers)
        assert all(0<c<=LIMIT and c*c<=h for c,h in zip((Q(x,1000) for x in numbers),terms,strict=True)),(name,terms)
        rem=7-rank if rank and rank<=7 else 0
        base=sum(Q(u,1000) for u in numbers)-Q(len(numbers),2)
        gain=0
        if untouched:
            p,g,r=untouched
            assert 0<r<=LIMIT and r*r<=p/(p+g)
            gain=rem*(r-Q(1,2))
        assert base+gain>=0 and name not in report
        report[name]=dict(marked_margin=base,remaining_gain=gain,entries=numbers,
                          min_total_margin=base+gain)
    q4=1-4*(1-v*v)
    line("old seven",[490,540],[q4,q4/(w*w)])
    c2=1-1/(2*A)
    line("diagonal two",[485,660],[c2,2*c2])
    assert c2>Q(485,1000)**2 and 1-1/(2*B)<Q(1,4)
    q=1-1/(v*v*Q(3,2))
    line("path seven or higher",[420,593],[q,2*q])
    q=1-1/(v*v*Q(4,3))
    assert v*v/6>=Q(1,8)
    line("simple pair seven or higher",[270,540],[q,4*q],2,(Q(1,8),Q(1,8),LIMIT))

    def cost(d):
        return Q(2*d,d+1)
    def contact(d):
        return Q(d,2*(d+1))
    def k(d,j):
        return Q(d+1-j,d*j)
    def path(d,s,l):
        return [s/k(d,j) for j in range(1,l+1)]
    for d,X in [(4,[210,340,510,660]),(5,[288,455,644,660])]:
        q=1-1/(cost(d)*A)
        a=1-1/(cost(d)*B)
        assert a<k(d,4)
        extra=None
        if d==4:
            assert B*cost(d)-1<Q(48,1000) and A*Q(4,25)/(4-cost(d))>Q(43,1000)
            extra=Q(43,1000),Q(48,1000),LIMIT
        else:
            assert k(d,5)<4*q
        line("first path "+str(d),X,path(d,q,4),d,extra)
    q=1-1/(cost(6)*A)
    assert k(6,4)*4>LIMIT**2 and 4*q>Q(1,5)
    line("first path from six",[329,465,569,658],[q*j for j in range(1,5)])

    # Two branches with costs b,c. The squared speeds at their respective
    # contact nodes increase separately in b and c whenever both are at most one.
    def both(b,c):
        g=b+c-1
        return g/b,g/c
    u,r=both(A,Q(1,2))
    line("two simple contacts",[485,660,660],[u,2*r,2*r])
    line("second cost half",[485,550],[u,r])
    line("high and third",[420,650],both(Q(81,100),Q(1,3)))
    line("high and quarter",[350,660],both(Q(86,100),Q(1,4)))
    line("high and quarter small",[270,480],both(Q(81,100),Q(1,4)),2,
         (Q(1,12),Q(11,100),Q(65,100)))
    for d,X in [(3,[210,280,480,660]),(4,[288,369,600,660,660])]:
        u,r=both(A,contact(d))
        a,b=both(B,contact(d))
        terms=path(d,r,d)
        for j in range(1,d+1):
            if k(d,j)<=b:
                terms[j-1]=min(terms[j-1],max(Q(1,4),k(d,j)/b))
        extra=None
        if d==3:
            assert B+contact(d)-1<Q(3,100)
            extra=Q(1,40),Q(3,100),Q(66,100)
        line("second path "+str(d),X,[u]+terms,d+1,extra)
    u,r=both(A,contact(5))
    a,b=both(B,Q(1,2))
    assert Q(413,1000)**2<r and b<Q(556,1000)**2 and 4*r>Q(1,5)
    line("second path from five",[329,413,583,666,568],
         [u,r]+[min(j*r,k(5,j)/b) for j in range(2,5)])

    u,r=both(A*Q(4,3),Q(1,4))
    line("heavy triple",[374,660,660],[u,r,4*u])
    assert 1-Q(3,4)*A*Q(3,2)<Q(1,3)
    u,r=both(A*Q(3,2),Q(1,4))
    line("heavy four",[485,660,500,660],[u,3*u,Q(1,4),r])
    # (1-a)/(3-4a) increases with a on this interval.
    heavy=(1-A)/(3-4*A)
    assert 1-Q(3,4)*heavy<Q(1,3)
    u,r=both(heavy,Q(1,4))
    line("light four",[413,485,519,660],[u,4*(1-B)*u,3*(1-B)*u/B,r])
    heavy=1/(4*(1-A))
    u,r=both(heavy,contact(2))
    assert 1/(4*(1-B))+contact(2)-1<Q(57,1000)
    line("light triple pair",[280,345,413,660],[u,u/B,r,4*r],4,
         (Q(1,24),Q(57,1000),Q(64,100)))
    u,r=both(heavy,contact(3))
    _,m=both(1/(4*(1-B)),contact(4))
    assert m<k(3,2)
    line("light triple three or four",[369,455,512,666],[u,u/B,r,r/k(4,2)])
    u,r=both(heavy,contact(5))
    line("light triple from five",[440,580,540],[u,r,u/B])
    return report


def measured(fixture):
    F,_,dot,walls,G,V,P,d,actual=fixture.example()
    margins=[]
    for p,I in enumerate(V):
        bounds=[]
        for i in I:
            J=set(I)-{i}
            q,=(q for q,K in enumerate(V) if J<set(K) and q!=p)
            a=dot(P[p],P[q])
            t=1-d[p]*d[q]/(a*a)
            # A lower bound for each clipped speed suffices.
            l,r=0,2000001
            while l+1<r:
                c=(l+r)//2
                if (t-Q(c,3000000)**2).sign()>=0:
                    l=c
                else:
                    r=c
            bounds.append(Q(l,3000000))
        margin=sum(bounds)-4
        assert margin>=0
        margins.append(margin)
    assert len(margins)==41
    return dict(vertices=len(margins),least_surplus=min(margins))
