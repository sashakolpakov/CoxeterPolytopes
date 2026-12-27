"""Three small components next to a component of rank at least six.

All quantities used to exclude a box are rational outward bounds.
"""
from itertools import product, combinations
from fractions import Fraction as Q
from check_compact_projection import lo, hi, J_lower, T
from check_compact_common_walls import low_dihedrals
from check_compact_component import weight

E = Q('.495')
p = 2-hi(3)
e = Q('.228')
quarter = Q(1,4)
half = Q(1,2)
one = Q(1)
zero = Q(0)


def H(x):
    return 4*x/(1-x)**2


def cost(f):
    return J_lower(f)**2


def structural():
    assert E-p<e and 2*p-E>Q('.04')
    assert 4*e/(1+3*e)<Q('.542')
    # Two contacts must cost 1/4 each. One of cost >=1/2 is impossible.
    a = J_lower(half/H(e))
    assert p+2*a*a>2*e
    assert cost(1/H(e))>e
    assert 3*H(e)/4<Q('1.5')
    # Complementary bound when the two perpendicular axes have R>1.
    z = T(e)
    assert 3*z<2 and cost(1-(2*z-1)*(1-z)/z)>2*e
    # Positive contact on a directed pair.
    assert 3*H(e)*Q('.21')<1 and 3*H(Q('.21'))*e<1
    small = E-Q('.42')
    assert 3*H(small)*T(e)<1
    assert J_lower(Q(1,3))>E-Q('.21')
    # The only heavier product in an unlinked pair costs 1/sqrt(2).
    assert J_lower(Q(2,3))>E
    assert J_lower((3+lo(5))/8)>E
    assert 2*J_lower(half)+p>2*E
    k = E-J_lower(half)
    assert k<Q('.081') and 3*H(k)*T(e)<1 and H(k)<Q(3,7)
    assert min(d.energy for d in low_dihedrals())>k
    # Projection off the other two normals for (.5,.5,1/sqrt(2)).
    h = lo(half)
    f = (h/2)/(1+h/2)
    F = 2*hi(half)/(1+hi(half))
    assert F<1 and F+f>1
    assert cost(1-(F+hi(half)/(2+hi(half))-1)*(1-2*h/(1+h))/f)>E

    # One singleton pointing to the large component.
    assert J_lower(Q(7,12))+2*p-E>E
    b = Q('.53')
    assert b*(4*b-1)>Q(4,7)
    assert Q(3,7)*cost(Q(3,7)/b)>Q(4,7)*e


def rank_two():
    count = 0
    for d in low_dihedrals():
        if d.w not in (zero,quarter) or d.energy>e:
            continue
        # None; the large component; the other singleton; node 0 or 1 of D.
        choices = ('-', 'L', 'S') + ((0,1) if d.k==3 else ())
        for targets in product(choices,repeat=2):
            if 'L'==targets[0]==targets[1] or targets==('S','S'):
                continue
            if all(t in (0,1) for t in targets):
                continue
            # When D has an extra contact, put it at the first singleton.
            if d.w and targets[1]=='S':
                continue
            qs = tuple({'-':zero,'L':Q(3,7),'S':quarter,0:Q(1,3),1:Q(1,3)}[t]
                       for t in targets)
            left,right = [],[]
            for j,t in enumerate(targets):
                if d.w and not j:
                    assert t not in (0,1) and 4*d.h>1
                    a,b = ((1-qs[j])/(4*x-1) for x in (d.H,d.h))
                elif t in (0,1):
                    a,b = qs[j]/d.upper[t],qs[j]/d.t[t]
                else:
                    a,b = quarter/d.H,quarter/d.h
                left.append(a)
                right.append(b)
            count += 1
            if any(x>H(e)*(1-q) or y<=q for x,y,q in zip(left,right,qs,strict=True)):
                continue
            if 'S' in targets:
                j = targets.index('S')
                i = 1-j
                a,b = (quarter*(1+(1-qs[i])/x) for x in (right[i],left[i]))
                if a>right[j] or b<left[j]:
                    continue
            elif left[0]*left[1]>quarter or right[0]*right[1]<quarter:
                continue
            raise ArithmeticError(d.key,targets,left,right)
    print('Dihedral alternatives excluded',count,flush=True)

def groups(root):
    a = (1+root(17))/8
    d = (1+root(13))/8
    return (((a,a,quarter/((1+(hi if root==lo else lo)(17))/8)),(1,None,None)),
            ((half,Q(3,4),half),(1,2,None)),
            ((d,d,d),(1,2,0)))


def data(index,root):
    h,out = groups(root)[index]
    q = tuple(Q(j!=None,4) for j in out)
    beta = tuple(root(1+a-b) for a,b in zip(h,q,strict=True))
    f = tuple(a/(1+a-b) for a,b in zip(h,q,strict=True))
    return h,out,beta,f


def sits(g,G):
    if G<0:
        return False
    if g<=0 or G>=weight(12,lo):
        return True
    return any(g<=weight(m,hi) and G>=weight(m,lo) for m in range(3,12))


def test_group(index,X,axis_lower):
    h,out,beta,f = data(index,lo)
    u,_,B,F = data(index,hi)
    # e_i bounds from three axes and from the unlinked pairs
    floors = list(map(cost,f))
    budget = 1-sum(floors)
    for i,j in combinations(range(3),2):
        if out[i]!=j and out[j]!=i:
            assert F[i]+F[j]<1
            budget = min(budget,1-cost(f[i]+f[j])-floors[3-i-j])
    assert Q(12,7)*X*X>budget
    assert max(F)<=half and H(X*X)/4<Q(3,2)
    print(index,'budget millionths',budget*10**6//1,flush=True)
    # Eliminate all external contact patterns at low X.
    counter = []
    for labels in product((0,3,4,5),repeat=3):
        if not any(labels):
            continue
        b = tuple(weight(m,lo) if m else zero for m in labels)
        c = tuple(weight(m,hi) if m else zero for m in labels)
        q = sum(x*x for x in b)
        if q>=1:
            continue
        upper = H(X*X)*(1-q)
        lower = max(x*x/y for x,y in zip(b,F,strict=True))
        if lower>=upper:
            continue
        d = tuple(b[i]*beta[i]+(b[j]/2 if j!=None else 0) for i,j in enumerate(out))
        D = tuple(c[i]*B[i]+(c[j]/2 if j!=None else 0) for i,j in enumerate(out))
        def ok(t,Tmax):
            return all(sits(lo(t*h[i])-D[i],hi(Tmax*u[i])-d[i]) for i in range(3))
        for step in range(128):
            a = lower+(upper-lower)*step/128
            b0 = lower+(upper-lower)*(step+1)/128
            if ok(a,b0):
                counter.append((labels,a*10**5//1,b0*10**5//1))
                break
    assert not counter, (index,counter)
    # Lower bound on the height before any foreign contacts.
    start = zero
    if index==2:
        # Common product 1/2 excluded separately by the native diagram.
        start = (3+lo(5))/8/u[0]
        for n in (6,7):
            end = Q(2*n,n+1)
            inner = Q(4*(n-1),n+1)
            assert 1+quarter/h[0] < min(2*end,inner)*(3+lo(5))/8
            assert 1+quarter/u[0] > end*weight(7,hi)**2
            assert 1+quarter/h[0] < end*weight(8,lo)**2
    if index<2:
        step = axis_lower/1024
        assert hi(step*max(u))<half
        for k in range(1024):
            if k and all(sits(lo(k*step*h[i]),hi((k+1)*step*u[i])) for i in range(3)):
                print('pure gap',k*step*10**6//1,flush=True)
                break
        else:
            start = axis_lower
    assert start >= axis_lower
    # A rectangular corner or the two common perpendicular endpoints.
    left = axis_lower/(1+axis_lower)
    right = T(X*X)
    worst = Q(10)
    assert left<right
    for step in range(256):
        l = left+(right-left)*step/256
        r = left+(right-left)*(step+1)/256
        y = floors.copy()
        for i in range(3):
            # Along singleton axis i the other coordinate is the smaller
            # of t and (1-f_i)/t, and similarly on the t-axis.
            for a,b,c,d in [
                (min(lo(l),(1-F[i])/hi(r)),min(hi(r),(1-f[i])/lo(l)),lo(f[i]),hi(F[i])),
                (lo(l),hi(r),min(lo(f[i]),(1-r)/hi(F[i])),min(hi(F[i]),(1-l)/lo(f[i])))]:
                z = (1-hi(max(zero,1-a*a-c*c))-b*X)/d
                if z>0:
                    y[i] = max(y[i],z*z)
        if sum(y)<worst:
            worst = sum(y)
            weak = l
    assert worst>E
    print('worst',worst*10**6//1,'near',weak*10**6//1,flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertion checks must be enabled')
    structural()
    rank_two()
    test_group(0,Q('.568'),Q('1.65'))
    test_group(1,Q('.55'),Q('.99'))
    test_group(2,Q('.58'),Q('1.13'))
