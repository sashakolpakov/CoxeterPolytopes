"""Moved polygon rows in the original common distance moments.

These apply to either short arm of a spherical D component of
rank nine or ten, also in the presence of another component.
No allocation of mass to a new diagram is required.
"""
from fractions import Fraction as Q
from .compact_distances import O,Z,root,down,up,code


def H(n,i,j):
    # Gram of the centered prefix sums on an A_(n-1) chart.
    return min(i,j)-Q(i*j,n)


def rmult(c,q,upper):
    return c*root(q,upper if c>=0 else not upper)


def data(n,a,offset):
    assert n in (9,10) and 3<=offset and offset+2<=n-3
    assert len(a)==n-1
    I = range(1,n)
    A = sum(a[i-1]*a[j-1]*H(n,i,j) for i in I for j in I)
    def d(i):
        return sum(a[j-1]*H(n,i,j) for j in I)
    g = minus = None
    for i in (offset,offset+1):
        k2 = Q(i*(n-i-1),(i+1)*(n-i))
        k,K = root(k2),root(k2,True)
        assert Q(1,2)<k<=K<1
        # (1+k-sqrt(2-2k))/(2 sqrt(k)) = P/c
        base = 1-(1+k-root(2-2*k,True))/(2*root(K,True))
        norm = 2*K/(1+K)
        total = sum(rmult(d(h),1/H(n,h,h),True) for h in (i,i+1))
        coeff = root(K,True)/(1+K) if total>=0 else root(k)/(1+k)
        val = up(base+coeff*total)
        g = val if g is None else max(g,val)
        minus = norm if minus is None else max(minus,norm)
    return A,g,up(minus)


def plane(p,D,i,offset,a,z,b,project=False):
    n = D[1]
    assert D[0]=='D' and n in (9,10) and i in (n-2,n-1)
    assert b>=0
    d = code(D)
    S,g,u = data(n,a,offset)
    assert 0<=u<=1
    m = p.V['N_'+d]
    e = p.V['E_'+d]
    x = [p.V[f'X_{d}_{j}'] for j in range(n)]
    other = 2*n-3-i
    # X.g with g = z U_i + sum_j a_j (1^j - j/n)
    # and the second short-arm unit dual for the last centered prefix.
    inner = z*x[i]
    for j,w in enumerate(a,1):
        if j==n-1:
            inner += rmult(w/2,n,False)*x[other]+rmult(w*(Q(1,2)-Q(j,n)),n,False)*x[i]
        else:
            inner += rmult(w,j,False)*x[j-1]+rmult(-w*j,Q(1,n),False)*x[i]
    k = f'{d}_{i}'
    t = p.V['T_'+k]
    h = m-2*p.V['Y_'+k]
    t2 = p.V[f'time_product_{d}_{i}_{i}']
    loss = 13*b*(p.V['wall_scale_'+k]-h)
    if project:
        # Chain positions start at one, B is indexed from zero.
        rho = min(root(Q(j*(n-j-1),(j+1)*(n-j))) for j in (offset,offset+1))
        loss = up(b*(1+1/rho)*root(Q(n,n-offset-1),True))*p.V[f'transverse_{d}_{i}_{offset}']
    return e-2*inner+(S+z*z)*m-2*b*(m-z*t-g*h)+b*b*(t2+u*(m-t2))+loss


def choices(n,offset,b):
    # Rational reference vector for one pair of consecutive bonds.
    # The test verifies every plane, irrespective of this choice.
    coords = list(map(Q,('.570','.399','.318','.262','.235','.215','.202','.190','.184')))[:n-1]+[Z]
    v = [x-y for x,y in zip(coords,coords[1:])]
    for j,m in enumerate((1,2,1),offset):
        v[j-1] -= down(Q(29,100)*b*Q(m,4)/root(H(n,j,j)))
    z = down(sum(coords)/root(n)-Q(19,20)*b)
    return tuple(v),z


def rows(p,D):
    if D[0]!='D' or D[1] not in (9,10):
        return
    n = D[1]
    for i in (n-2,n-1):
        for j in range(3,n-4):
            for b in (1,2,3,4,5):
                a,z = choices(n,j,Q(b))
                row = plane(p,D,i,j,a,z,Q(b))
                p.ge(f'shifted_{code(D)}_{i}_{j}_{b}',row)
                row = plane(p,D,i,j,a,z,Q(b),True)
                p.ge(f'projected_{code(D)}_{i}_{j}_{b}',row)

def transverse_point(P,n,goal):
    from .compact_wall_scales import modified
    y = modified(P,n,goal)
    d = 'D'+str(n)
    rho = Q(3,50)
    for j in range(n):
        size = n if j>=n-2 else j+1
        y[f'X_{d}_{j}'] += down(Q(min(size,6),200)/root(size,True))
    for i in (n-2,n-1):
        tag = f'{d}_{i}'
        # Mean transverse vector rho*(1_[1,4]-4*U_i/sqrt(n)).
        # Small diagonal slack in the transverse products absorbs
        # outward rounding. This is a relaxation witness only.
        for j in range(n-2):
            key = f'transverse_{tag}_{j}'
            y[key] = down(rho*H(n,4,j+1)/root(j+1,True))
        y[f'transverse_{tag}_{2*n-3-i}'] = down(8*rho/(n*root(n,True)))
        y['centre_transverse_'+tag] = down(rho*(2*y[f'X_{d}_3']-4*y['X_'+tag]/root(n)))
        y[f'normal_product_{tag}_{i}'] = Q(3,100)
        y['wall_scale_'+tag] += Q(1,25)
        y['Z_'+tag] -= Q(1,100)
    y[f'normal_product_{d}_{n-2}_{n-1}'] = rho*rho*(H(n,4,4)-Q(32,n*n))
    return y


def energy_rows(p,D,psd):
    from .compact_distances import types,Row
    d = code(D)
    m = p.V['N_'+d]
    energy = p.V['E_'+d]+sum((p.V[f'V_{code(F)}_{d}'] for F in types(p.n)
                              if F[1]+D[1]<=p.n),Row())
    a = Q(121,400)*energy
    for i in range(D[1]):
        k = f'{d}_{i}'
        g = k+'_'+str(i)
        b = p.V['T_'+k]-p.V['X_'+k]-p.V['centre_transverse_'+k]
        c = m+p.V['normal_product_'+g]-p.V['time_product_'+g]
        for j,s in enumerate((Q(1,2),O,Q(3,2),2*O,Q(5,2),3*O,4*O)):
            p.ge(f'normalized_height_{k}_{j}',a-2*s*b+s*s*c)
        if psd:
            p.psd('normalized_height_gram_'+k,[[a,b],[b,c]])
