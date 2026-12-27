"""Unrestricted dihedral component with two singleton neighbours.

The remaining component has rank at least four. Only scalar consequences
of acuteness, residual norms and feasible points are used.
"""
from fractions import Fraction as Q
from itertools import product
from check_compact_projection import T, J_lower, lo, hi
from check_compact_common_walls import F
from check_compact_three_small import H, sits, weight

E = Q('.552')
p = 2-hi(3)
g = lo(3)-hi(2)
cap = Q('.235')
half, quarter, one, zero = Q(1,2), Q(1,4), Q(1), Q(0)


def gap_ok(a,b):
    return b>=0 and sits(a,b)


def pair(a,b,A,B):
    # A lower bound on the pair energy from interval enclosures for
    # two squared tangents and no intercomponent arrows.
    if a+b>=1:
        inter = one
    else:
        inter = F(a+b)
    if A+B<=1:
        return inter
    loss = min((A+B-1)*(1-a)/b if b else one,(A+B-1)*(1-b)/a if a else one,one)
    return min(inter,F(1-loss))


def trial(d,target,large,shared):
    q = tuple({'-':zero, 'L':large, 'S':quarter, 0:Q(1,3),1:Q(1,3)}[s] for s in target)
    # The dihedral opposite points to singleton 0 when it points anywhere.
    def overlap(i):
        return quarter if d.w and i==1 and target[i]=='S' else zero
    def check(l,r):
        f = tuple(x/(1+x-c) for x,c in zip(l,q,strict=True))
        u = tuple(x/(1+x-c) for x,c in zip(r,q,strict=True))
        e = [F(t) for t in f]+[d.energy]
        if sum(e)>E or any(a>cap for a in e[:2]):
            return False
        b = [lo(1+x-c) for x,c in zip(l,q,strict=True)]
        B = [hi(1+x-c) for x,c in zip(r,q,strict=True)]
        base = [g,g]
        for i,j in ((0,1),(1,0)):
            t = target[i]
            if t=='L':
                if r[i]<=q[i] or q[i]*F(min(one,q[i]/r[i])) >= (1-q[i])*cap:
                    return False
            if t=='S' and r[i]*u[j]<quarter:
                return False
            low = lo(l[i]*d.h)-overlap(i)
            high = hi(r[i]*d.H)-overlap(i)
            if t in (0,1):
                low -= hi(q[i]*d.H/d.t[t])
                high -= lo(q[i]*d.h/d.upper[t])
            elif d.w and not i:
                low -= B[i]/2
                high -= b[i]/2
            else:
                if not overlap(i) and high<half:
                    return False
                for a,A in zip(d.t,d.upper,strict=True):
                    base[i] = max(base[i],pair(a,f[i],A,u[i]))
            if not gap_ok(low,high):
                return False
        low,high = lo(l[0]*l[1])-shared,hi(r[0]*r[1])-shared
        third = p
        if 'S' in target:
            j = 1-target.index('S')
            low -= B[j]/2
            high -= b[j]/2
        else:
            if not shared and high<half:
                return False
            third = max(third,pair(f[0],f[1],u[0],u[1]))
        if not gap_ok(low,high):
            return False
        return (third+e[2]<=E and base[1]+e[0]<=E and base[0]+e[1]<=E
                and third+base[0]+base[1]<=2*E)

    def split(l,r,depth):
        if not check(l,r):
            return 1
        if depth>=30:
            raise ArithmeticError('open',d.key,target,large,shared,tuple(map(float,l)))
        i = int(r[1]-l[1]>r[0]-l[0])
        m = ((l[i]+r[i])/2,)
        return split(l,r[:i]+m+r[i+1:],depth+1)+split(l[:i]+m+l[i+1:],r,depth+1)
    return split(q,tuple(H(cap)*(1-c) for c in q),0)



class Common:
    def __init__(self,k,labels,w):
        self.k,self.w = k,w
        self.key = k,labels,w
        def data(root):
            c = weight(k,root)
            a = weight(labels[0],root)
            b = weight(labels[1],root) if len(labels)>1 else zero
            M = tuple((x+c*y)**2/(1-c*c) for x,y in ((a,b),(b,a)))
            return (a*a+2*c*a*b+b*b)/(1-c*c)+w-1,M
        self.h,v = data(lo)
        self.H,V = data(hi)
        self.t = [self.h/x for x in V]
        self.upper = [self.H/x for x in v]


def common_cases():
    assert H(dmax)*(1-weight(11,lo)**2)<Q(4,3)*weight(11,lo)**2-1
    assert H(dmax)*Q(3,4)<quarter/(1-weight(11,lo)**2)-1
    assert 3*dmax/(1+3*dmax)<half
    for k in range(3,11):
        for l in range(3,11):
            for b in (0,*range(3,l+1)):
                if (not b and (k,l) in [(3,6),(6,3),(4,4)]) or (k,l,b)==(3,3,3):
                    continue
                labels = (l,b) if b else (l,)
                for w in (zero,quarter,Q(5,12)):
                    d = Common(k,labels,w)
                    if d.H<=w or d.h>H(dmax)*(1-w-weight(l,lo)**2):
                        continue
                    assert d.h>w
                    if max(d.t)>T(dmax):
                        continue
                    assert max(d.upper)<1
                    d.energy = max(F(max(d.t)),sum(J_lower(t) for t in d.t)**2/(2+2*weight(k,hi)))
                    if d.energy>dmax:
                        continue
                    assert w!=Q(5,12) and (not w or k!=3), d.key
                    yield d

def main():
    assert E-g<cap and 4*cap/(1+3*cap)<Q(7,12)
    assert F(1/H(cap))>cap
    count = leaves = 0
    for d in common_cases():
        if d.w not in (0,quarter):
            continue
        opts = ('-','S','L')+((0,1) if d.k==3 else ())
        for target in product(opts,repeat=2):
            if target==('S','S'):
                # Mutual arrows require squared heights product >=9/4.
                assert 3*H(cap)/4<Q('1.5')
                continue
            if not d.w and str(target[0])>str(target[1]):
                continue
            for large in ([Q(5,12)] if 'L' in target else [zero]):
                shared = [zero]
                if target==('L','L'):
                    shared = [large,half-large]
                if all(i in (0,1) for i in target):
                    shared = [Q(1,3) if target[0]==target[1] else Q(1,6)]
                for w in shared:
                    count+=1
                    leaves += trial(d,target,large,w)
    print('Common dihedral',count,'cases',leaves,'leaves',flush=True)



# The two directions in the dihedral component have distinct opposites.
# The target j of an arrow from singleton i is indexed by 1, and y is
# its squared tangent. Value -1 means no arrow between the singletons,
# 0 means a directed pair with no further contact, 1 a directed pair
# whose target contacts node 0 of the A2.
dmax = Q('.285')
stop = Q('.15')


def distinct_setup():
    assert E-p<dmax and T(dmax)<Q('.691')
    # On D the two projected walls are pure along the two axes and
    # orthogonal. The projected heights are bounded by H(dmax).
    assert J_lower(half)>dmax
    k = Q('.7')
    assert lo(1-1/(4*(1+H(dmax))))/2+lo(Q(3,4)/(4*(1+H(dmax))))>k
    assert J_lower(k*k)>dmax
    assert F(1-(1-Q(1,12))/(3*(1+Q(1,12))))>dmax
    # From f1 f2=1/4 and the projected vertex.
    assert (Q('.39')+quarter/Q('.39')-half)/Q(3,4)>T(dmax)
    assert (Q('.641')+quarter/Q('.641')-half)/Q(3,4)>T(dmax)
    assert Q('.641')/Q('.359')*T(dmax)<Q('1.25')
    # The two singleton alternatives.
    assert Q(4)*dmax/(1+3*dmax)<Q(2,3)
    assert 3*H(dmax/2)*dmax<1
    assert Q(9,10)/Q(13,10)>T(dmax)
    # Directed pair: an effective arrow source costs q=1/4.
    # Check H(e_source)T(e_target)>=1/3 for all forbidden targets.
    for k in range(150,285):
        assert 3*H(dmax-Q(k,1000))*T(Q(k+1,1000))<1
    assert Q(2,5)*F(Q(2,5)/(Q(3,5)*H(stop)))>Q(3,5)*stop


def options(k):
    # Costs on the large component of rank five.
    foreign = (zero,Q(5,12),half,Q(5,8),Q(2,3),Q(3,4),Q(5,6))
    for x,y in product((zero,quarter,half),repeat=2):
        for z in foreign:
            if x+y+z<1 and max(x,y)<Q('1.25')*(1-x-y-z):
                yield x,y,z


def distinct_trial(tag):
    def valid(left,right):
        m,n = left
        M,N = right
        f = (m,quarter/M)
        u = (M,quarter/m)
        if min(f)>half:
            return False
        y = (1-n)/(1+3*n) if tag==-1 else 1/(1+3*n)
        Y = (1-N)/(1+3*N) if tag==-1 else 1/(1+3*N)
        # The first singleton has the larger tangent for a pure pair.
        if tag==-1 and n>Q(1,3):
            return False
        s,S = (Y,n),(y,N)
        prices = list(map(F,s))
        cost = max(p,sum(prices))
        if tag==-1:
            cost = max(cost,F(Y+n))
        if cost>dmax:
            return False
        quad,Quad = (sum(f)-half)/Q(3,4),(sum(u)-half)/Q(3,4)
        price = max(p,F(quad))
        if price+cost>E:
            return False
        w = (quarter if tag!=-1 else zero,Q(1,3) if tag==1 else zero)
        a = tuple(x*(1-c)/(1-x) for x,c in zip(s,w,strict=True))
        A = tuple(x*(1-c)/(1-x) for x,c in zip(S,w,strict=True))
        if tag==1 and A[1]*u[0]<Q(1,3):
            return False
        b = tuple(lo(1+x-c) for x,c in zip(a,w,strict=True))
        B = tuple(hi(1+x-c) for x,c in zip(A,w,strict=True))
        domain = []
        for i in range(2):
            possible = []
            for v in choices:
                r = 1-sum(v)
                z,Z = r*f[i]/(1-f[i]),r*u[i]/(1-u[i])
                if v[2]>=Z or any(v[j]>S[j]*Z for j in range(2)):
                    continue
                d,D = lo(Q(3,4)*(r+z)),hi(Q(3,4)*(r+Z))
                if not gap_ok(d,D):
                    continue
                for j in range(2):
                    low = lo(z*a[j])-hi(v[j])*B[j]
                    high = hi(Z*A[j])-lo(v[j])*b[j]
                    if not j and tag!=-1:
                        low -= hi(v[1])/2
                        high -= lo(v[1])/2
                    if j and tag==1:
                        low -= D*Q(2-i,3)
                        high -= d*Q(2-i,3)
                    if not gap_ok(low,high):
                        break
                    if v[j]==0 and not (j and tag==1):
                        if pair(f[i],s[j],u[i],S[j])+prices[1-j]>E:
                            break
                else:
                    possible.append(v)
            if not possible:
                return False
            domain.append(possible)
        for v,r in product(*domain):
            if any(x*y for x,y in zip(v,r,strict=True)):
                continue
            for j in range(2):
                if v[j]+r[j]==0 and not (j and tag==1):
                    if pair(quad,s[j],Quad,S[j])+prices[1-j]>E:
                        break
            else:
                return v,r
        return False

    def split(l,r,depth):
        good = valid(l,r)
        if not good:
            return 1
        if depth>=32:
            raise ArithmeticError('distinct',tag,good,tuple(map(float,l)))
        i = int(r[1]-l[1]>r[0]-l[0])
        m = ((l[i]+r[i])/2,)
        return split(l,r[:i]+m+r[i+1:],depth+1)+split(l[:i]+m+l[i+1:],r,depth+1)
    choices = tuple(options(tag))
    print('distinct',tag,split((Q('.39'),Q('.1')),(Q('.641'),T(stop if tag!=-1 else dmax)),0),flush=True)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertion checks must be enabled')
    main()
    distinct_setup()
    for tag in (-1,0,1):
        distinct_trial(tag)
