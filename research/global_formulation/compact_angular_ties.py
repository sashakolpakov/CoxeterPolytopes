"""Reconstruct all supports in the single angular rule. Permit a repeated largest type."""
from fractions import Fraction as Q
from . import compact_angular_profile as profile
from .compact_angular_profile import t,Z
DESCRIPTION='research/global_formulation/compact_angular_ties.md'


def repeat(n,T,h,m,y,levels):
    """Reserve two largest, equal components. The outside has h-1 components."""
    r=T[1]
    k=n-2*r
    assert 0<k<r and 1<=h-1<=k and 1<=m<=t.DEN and 0<y<.5
    assert all(1<=v<=t.DEN for v in levels.values())
    X=t.angle.sample(T,m,t.DEN)
    A=2*t.internal(T,m)[0]
    b=[Z]*r
    c=Z
    for i,x in enumerate(X):
        for z in X:
            a,u,v=t.right(x,z)
            # The two occurrences have identical diagonal corrections.
            assert (a,v,u)==t.right(z,x)
            A+=a
            b[i]+=u
        a,u,v=t.right(x,y)
        A+=2*k*a
        b[i]+=k*u
        c+=2*v
    a,p,q=t.right(y,y)
    assert p==q
    costs={U:t.internal(U,j)[0]+a*U[1]*(k-U[1])/2 for U,j in levels.items()}
    floor=A+profile.minimum(k,h-1,costs,k,False)
    if not t.test(T,m,b,floor):
        return None
    for U,j in levels.items():
        d=U[1]
        rest=profile.minimum(k-d,h-2,costs,k,False)
        if not t.test(U,j,[c+(k-d)*p]*d,A+costs[U]+rest):
            return None
    return dict(leader=T,others=h,second=r,m=m,y=str(y),multiplicity=2,floor=floor,
                levels={U[0]+str(U[1]):j for U,j in levels.items()})


def tied(n,T,h,d):
    assert n==11 and T==('A',4) and h in (3,4) and d==4
    types=tuple(U for U in profile.options(n,T,h,d) if U!=('D',4))
    assert ('A',4) in types
    assert set(types)-{T}=={('A',j) for j in range(1,5-h+1)}
    for m,y,levels in profile.choices(n,T,h,d,types):
        a=profile.verify(n,T,h,d,m,y,levels)
        if a:
            return dict(a,multiplicity=1)
    others=tuple(U for U in types if U!=T)
    for m,y,levels in profile.choices(n,T,h,d,others):
        a=repeat(n,T,h,m,y,levels)
        if a:
            return a
    for m in range(15,33):
        for j in range(1,22):
            levels={U:t.level(U[1]*(32-m)/96) for U in others}
            a=repeat(n,T,h,m,j/100,levels)
            if a:
                return a
    return None


def replay(block):
    n=block['n']
    records={(tuple(a['leader']),a['others'],a['second']):a for a in block['proof']}
    assert len(records)==len(block['proof'])
    done=[]
    extra=[]
    missed=[]
    def covered(T,h=None,d=None):
        key=T,h,d
        if key not in records:
            return False
        rec=records.pop(key)
        required=profile.options(n,T,h,d)
        levels={U:rec['levels'][U[0]+str(U[1])] for U in required}
        assert len(levels)==len(rec['levels'])
        a=profile.verify(n,T,h,d,rec['m'],float(rec['y']),levels)
        assert a and a['floor']==Q(rec['floor'])
        done.append(key)
        return True
    for r in range(1,n+1):
        k=n-r
        for T in t.types(n,r):
            if covered(T):
                continue
            assert k>0
            for h in range(1,k+1):
                if h*r<k or covered(T,h):
                    continue
                for d in range(1,r+1):
                    if not h-1<=k-d<=(h-1)*d or covered(T,h,d):
                        continue
                    a=tied(n,T,h,d)
                    if a:
                        extra.append(a)
                    else:
                        missed.append((T,h,d))
    # D4 takes priority in a tie. Its supports permit all the other types.
    assert not records
    if n==11:
        assert len(extra)+len(missed)==2
    else:
        assert not extra and not missed
    print("Full check",n,len(done),"old supports",len(extra),"new",missed,"open",flush=True)
    return dict(n=n,replayed=len(done),extra=extra,open=missed)
