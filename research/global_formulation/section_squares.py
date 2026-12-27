"""Construct nonnegative supporting squares for the geometry in section_lp.md."""
from fractions import Fraction as Q
from math import sqrt


def dot(v,w):
    return sum(a*b for a,b in zip(v,w,strict=True))


def moments(row, support):
    """Evaluate a square on the original rational input, with no tolerance."""
    G,b = row['G'],row['b']
    assert min(support.values())>0 and all(0<=i<len(b) for i in support)
    assert row['kind'] in ('finite','ideal')
    if row['kind']=='ideal':
        assert sum(support.values())==1 and row['budget']==0
    linear = sum(b[i]*v for i,v in support.items())
    square = sum(w*sum(v*G[i][j] for j,v in support.items()) for i,w in support.items())
    assert all(isinstance(x,(Q,int)) for x in (linear,square,row['budget'])) and square>=0
    return linear,square


def solve(mat,rhs,exact):
    """One small linear system on a set of directions, with partial pivoting."""
    a = [r[:]+[v] for r,v in zip(mat,rhs,strict=True)]
    n = len(a)
    for j in range(n):
        i = max(range(j,n),key=lambda i:abs(a[i][j]))
        if not a[i][j] or (not exact and abs(a[i][j])<1.e-15):
            raise ArithmeticError('dependent support')
        a[j],a[i] = a[i],a[j]
        y = a[j][j]
        a[j] = [x/y for x in a[j]]
        for i in range(j+1,n):
            y = a[i][j]
            if y:
                a[i] = [u-y*v for u,v in zip(a[i],a[j],strict=True)]
    x = [0]*n
    for i in reversed(range(n)):
        x[i] = a[i][-1]-dot(x[i+1:],a[i][i+1:n])
    return x


def weights(row,exact=False):
    """Build a square. Only the rational substitution at the end is evidence.

    On an affine face solve for the projection of the origin. Move toward
    a violated row, leaving the face when one coefficient reaches zero.
    Ideal combinations have a further unit-sum equation.
    """
    num = Q if exact else float
    G = [[num(x) for x in z] for z in row['G']]
    b = [num(x) for x in row['b']]
    n = len(G)
    ideal = row['kind']=='ideal'
    delta = num(0) if exact else 1.e-12
    active = []
    if ideal:
        active.append(max(range(n),key=lambda i:2*b[i]-G[i][i]))

    def mat():
        a = [[G[i][j] for j in active] for i in active]
        if ideal:
            a = [r+[num(1)] for r in a]+[[num(1)]*len(a)+[num(0)]]
        return a

    def attempt(A,x):
        if exact:
            w = {i:v for i,v in zip(A,x,strict=True) if v>0}
        else:
            w = {i:Q(round(v*10**11),10**11) for i,v in zip(A,x,strict=True) if v>0}
            w = {i:v for i,v in w.items() if v}
        if not w:
            return
        if ideal:
            s=sum(w.values())
            w={i:v/s for i,v in w.items()}
        l,q = moments(row,w)
        if 2*l-q>=row['budget']:
            return w

    for _ in range(3*n+40):
        coeff = solve(mat(),[b[i] for i in active]+[num(1)]*int(ideal),exact)
        dual = coeff.pop() if ideal else num(0)
        if min(coeff,default=0)<-delta:
            raise ArithmeticError('negative multiplier')
        value = sum(b[i]*w for i,w in zip(active,coeff,strict=True))+dual
        if value>=num(row['budget'])-delta:
            w = attempt(active,coeff)
            if w:
                return w
        def residual(i):
            return b[i]-dual-sum(G[i][j]*z for j,z in zip(active,coeff,strict=True))
        if len(active)==n:
            break
        pick = max((i for i in range(n) if i not in active),
                   key=lambda i:float(residual(i))/max(1e-20,sqrt(float(G[i][i]))))
        if residual(pick)<=delta:
            break
        path = num(0)
        for _ in range(len(active)+1):
            r = [-G[i][pick] for i in active]+[num(-1)]*int(ideal)
            direction = solve(mat(),r,exact)
            beta = direction.pop() if ideal else num(0)
            curvature = G[pick][pick]+dot([-v for v in r[:len(active)]],direction)+beta
            dist = residual(pick)-G[pick][pick]*path
            limits = [(-c/v,i) for i,(c,v) in enumerate(zip(coeff,direction,strict=True)) if v<-delta]
            limit,k = min(limits, default=(None,None))
            if curvature>delta and (limit is None or dist<=limit*curvature):
                active.append(pick)
                break
            if k is None:
                # A positive affine circuit can be scaled until it gives a square.
                for power in range(40):
                    t=num(2**power)
                    w=attempt(active+[pick],[c+t*v for c,v in zip(coeff,direction,strict=True)]+[path+t])
                    if w:
                        return w
                raise ArithmeticError('unresolved null direction')
            path+=limit
            coeff=[c+limit*v for c,v in zip(coeff,direction,strict=True)]
            dual+=limit*beta
            active.pop(k)
            coeff.pop(k)
    return None


def make_square(row):
    n=len(row['b'])
    M=row['G']
    assert n==len(M)>0 and all(len(r)==n for r in M)
    assert all(M[j][i]==M[i][j] for i in range(n) for j in range(i))
    assert all(isinstance(t,(int,Q)) for r in M+[row['b']] for t in r)
    try:
        w=weights(row)
    except ArithmeticError:
        w=None
    if not w:
        w=weights(row,True)
    if not w:
        raise ValueError('no supporting square for '+row['name'])
    a,q=moments(row,w)
    assert 2*a-q>=row['budget']
    return dict(a=a,q=q,B=row['budget'],weights=sorted(w.items()),rows=n)
