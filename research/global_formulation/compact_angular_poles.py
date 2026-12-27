"""The endpoint of a failed simultaneous replacement. Actual wall tests in H8."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

DESCRIPTION="research/global_formulation/compact_angular_poles.md"
SAMPLES=tuple(Q(i,20) for i in range(2,16))


def prices(u):
    assert 0<u<1
    a=(1-u)/(1+u)
    b=(1-u)**2/u
    return a+b/(1-u*u),b,u/(1+u)


def coeff(l,u):
    if hasattr(l,"sign"):
        assert l.sign()>=0 and (1-l).sign()>0
    else:
        assert 0<=l<1
    a,b,_=prices(u)
    unit=1+l*0
    c=(unit*b)/((1+l)*(1+l))
    # e - a*h + c*(speed sum + 2l*h)
    return 2*l*c-a,c


def add(p):
    from .compact_angular_disks import sz,gr,join,up
    capacity=sz.capacities(p)
    counts=defaultdict(list)
    p.registry="failed_replacement"
    before=len(p.B)
    for key,(l,*_) in capacity.items():
        if key[1]>2:
            l=max(l,Q(1,2))
        tag=join(5,*key)
        z,b,c=(p.V[join("size_"+s,tag)] for s in ("z","b","c"))
        w=p.V[join("face_speed",tag)]
        counts[key[0]].append((l,z,b+c,w))
    for r,U in sorted(counts.items()):
        for j,u in enumerate(SAMPLES):
            def row(l,z,e,w):
                a,b=coeff(l,u)
                return e+up(a)*(z+e)+up(b)*w
            p.ge(join("pole",r,j),gr.sumrow(row(*x) for x in U))
    return dict(added=len(p.B)-before,ranks=len(counts),classes=len(capacity))


def measured(fixture):
    F,data,dot,walls,G,V,P,d,actual=fixture.example()
    zero,one=F(0),F(1)
    z=[F(Q(x["a"])+Q(x["b"])/2,Q(x["b"])/2) for x in data["geometry"]["interior_point"]]
    H=[dot(z,v)*dot(z,v)/h for v,h in zip(P,d,strict=True)]
    delta=-dot(z,z)
    idx={frozenset(A):p for p,A in enumerate(V)}
    assert len(idx)==len(V)==41
    f=[-dot(z,w) for w in walls]
    D=[[-dot(p,q) for q in P] for p in P]
    N=[[-dot(p,w) for w in walls] for p in P]
    @lru_cache(None)
    def face(S):
        return frozenset(p for A,p in idx.items() if S<=A)
    @lru_cache(None)
    def inv(S):
        return fixture.inverse([[G[i][j] for j in S] for i in S],F)
    @lru_cache(None)
    def height(S):
        a=tuple(sorted(S))
        x=[f[i] for i in a]
        return delta+fixture.bilinear(x,inv(a),x)
    def speed(p,q):
        return one-d[p]*d[q]/(D[p][q]*D[p][q])
    @lru_cache(None)
    def pole(S,h):
        a=tuple(sorted(S))
        C=inv(a)
        b=[-sum((x*G[j][h] for x,j in zip(row,a,strict=True)),zero) for row in C]
        assert min(x.sign() for x in b)>=0
        Y=[w+sum((c*walls[j][k] for j,c in zip(a,b,strict=True)),zero) for k,w in enumerate(walls[h])]
        h2=-dot(Y,Y)
        assert h2.sign()>0 and dot(Y,walls[h])==-h2 and dot(Y,z).sign()<0
        for j,w in enumerate(walls):
            if j in S:
                assert dot(Y,w)==0
            else:
                assert dot(Y,w).sign()<=0
        return Y,h2
    def bound(p,J,Qo):
        # Gram on the full edge displacements t_i U_i.
        K=[[one-d[p]*D[i][j]/(D[p][i]*D[p][j]) for j in Qo] for i in Qo]
        t=[K[i][i] for i in range(len(J))]
        assert all(x==speed(p,i) and x.sign()>0 for x,i in zip(t,Qo,strict=True))
        for r in range(len(J),0,-1):
            for U in combinations(range(len(J)),r):
                C=fixture.inverse([[K[i][j] for j in U] for i in U],F)
                b=[sum((c*t[j] for c,j in zip(row,U,strict=True)),zero) for row in C]
                if any(x.sign()<0 for x in b):
                    continue
                h=[sum((c*row[j] for c,j in zip(b,U,strict=True)),zero) for row in K]
                if any((a-v).sign()<0 for a,v in zip(h,t,strict=True)):
                    continue
                assert all(h[i]==t[i] for i in U)
                B=sum((c*t[i] for c,i in zip(b,U,strict=True)),zero)
                assert (B-1).sign()>0 and (sum(t,zero)-B).sign()>=0
                return B,K,t
        raise AssertionError("No active set")
    def test_matrix(A):
        n=len(A)
        assert all(e.sign()>=0 for row in A for e in row)
        for r in range(1,n+1):
            for S in combinations(range(n),r):
                M=[[A[i][j] for j in S] for i in S]
                for t in range(r):
                    assert M[t][t].sign()>0
                    for i in range(t+1,r):
                        ratio=M[i][t]/M[t][t]
                        for j in range(t+1,r):
                            M[i][j]-=ratio*M[t][j]
    counts=Counter()
    ranks=Counter()
    img=set()
    long=defaultdict(Counter)
    rows=defaultdict(lambda:zero)
    for I,p in idx.items():
        assert height(I)==H[p]
        end={}
        new={}
        for i in I:
            q,=face(I-{i})-{p}
            end[i]=q
            h,=set(V[q])-I
            new[i]=h
        failed=[]
        for k in range(2,len(set(new.values()))+1):
            for J in combinations(sorted(I),k):
                C=frozenset(J)
                T=frozenset(new[i] for i in J)
                if len(T)!=k:
                    continue
                R=I-C
                if (R|T) in idx:
                    assert k!=2 or len(face(R))==4
                    continue
                if any(U<=C for U in failed):
                    continue
                failed.append(C)
                assert not face(R|T)
                if k==2:
                    assert len(face(R))>=5
                for s in range(1,k):
                    for U in combinations(J,s):
                        assert (I.difference(U).union(new[i] for i in U)) in idx
                A=[[one-d[p]*N[q][new[i]]/(N[p][new[i]]*D[p][q])
                              for q in (end[j] for j in J)] for i in J]
                test_matrix(A)
                bstar=[sum(row,zero) for row in fixture.inverse(A,F)]
                assert all(x.sign()>0 for x in bstar)
                B,K,t=bound(p,J,[end[i] for i in J])
                star=fixture.bilinear(bstar,K,bstar)
                assert (star-1).sign()>0 and (B-star).sign()>=0
                Z=height(R)
                e=H[p]-Z
                ranks[k]+=1
                counts["failures"]+=1
                for i in J:
                    h=new[i]
                    S=R|(T-{h})
                    q=idx[S|{i}]
                    r,=face(S)-{q}
                    mark=R,r,q
                    assert mark not in img
                    img.add(mark)
                    counts["last_edges"]+=1
                    Y,h2=pole(S,h)
                    a=-dot(P[p],Y)
                    assert a.sign()>0
                    s=one-d[p]*h2/(a*a)
                    assert (star*s-1).sign()>=0 and (speed(p,r)-s).sign()>=0
                    # The new normal height decreases in the Klein coordinates.
                    lo=N[r][h]/D[p][r]
                    mid=-dot(Y,walls[h])/a
                    hi=N[q][h]/D[p][q]
                    assert (hi-lo).sign()>0 and (mid-lo).sign()>=0 and (hi-mid).sign()>=0
                    for u in SAMPLES:
                        b0,b1,b2=prices(u)
                        assert (e-H[p]*(b0-b1*star)-b2*(H[p]-H[r])).sign()>=0
                        counts["pointwise"]+=1
                    if p in actual:
                        _,centre,_,_=actual[p]
                        a0=-dot(centre,P[p])
                        ht=a0*a0/d[p]
                        l=[-dot(centre,walls[j]) for j in sorted(R)]
                        t0=-dot(centre,centre)+fixture.bilinear(l,inv(tuple(sorted(R))),l)
                        ef=one-t0/ht
                        assert (4*star*ef-(1+ef)*(1+ef)).sign()>=0
                        counts["farthest"]+=1
                    if k!=2:
                        continue
                    long[R][r]+=1
                    # Use the inner product of the displacements itself.
                    l=K[0][1]
                    assert l.sign()>=0 and (one-l).sign()>0
                    w=t[0]+t[1]
                    assert (w+2*l-B*(1+l)*(1+l)).sign()>=0
                    for j,u in enumerate(SAMPLES):
                        x,y=coeff(l,u)
                        rows[R,j]+=e+H[p]*(x+y*w)
        if p%10==0:
            print("last endpoint",p,dict(counts),flush=True)
    target=set()
    for I in idx:
        for J in combinations(I,2):
            R=I.difference(J)
            if len(face(R))>=5:
                target.add(R)
    assert set(long)==target
    for R,v in long.items():
        assert set(v)==face(R) and set(v.values())=={2}
        for j in range(len(SAMPLES)):
            assert rows[R,j].sign()>=0
    assert len(rows)==len(target)*len(SAMPLES)
    print("minimal failures",dict(ranks),"counts",dict(counts),"long faces",len(long),flush=True)
    return dict(counts=dict(counts),ranks=dict(ranks),ordered_images=len(img),
                distinct_poles=pole.cache_info().currsize,long_polygons=len(long),price_rows=len(rows))
