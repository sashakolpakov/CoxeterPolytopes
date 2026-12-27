"""Radius of a two-face from its angles at a common interior centre."""
from functools import lru_cache
from math import isqrt
from compact_wall import I,S,O,Z,Q,low,up,lo,hi


@lru_cache(None)
def radius(cosine,sides,corners=0,tip=0):
    """Return a lower bound on the pair energy, at integer scale S.

    The p-cosine and sum of adjacent deficits are rounded down. For a
    quadrilateral tip bounds the cosine at the opposite corner.
    """
    assert 0<=cosine<S and sides>=3 and 0<=corners and 0<=tip<S
    A = isqrt(((S+cosine)*S*S)//(S-cosine))
    B = isqrt(((S+tip)*S*S)//(S-tip))
    # Use lower factors on the complete expression, including 1/r.
    vals = [A,A,S*S//(A+1)]
    if sides>=4:
        vals += [B]+[S]*(sides-4)
    if corners:
        vals.append(corners//2)
    def excluded(v):
        # At sqrt(1-E)=v/S, a negative imaginary part proves a
        # partial sum has already exceeded pi.
        a,b = 1,0
        for t in vals:
            a,b = a*S*S-b*t*v,b*S*S+a*t*v
            if b<0:
                return True
        return False
    l,h = 0,S
    if not excluded(h):
        return 0
    while l+1<h:
        t = (l+h)//2
        if excluded(t):
            h = t
        else:
            l = t
    return S-((h*h+S-1)//S)


def discretize(t):
    return min(S-1,t//500000*500000)


def near_angle(g):
    assert 0<=g<=S
    return g+g**3//(6*S**2)


def axis(D,w,j):
    k = w.cell.kind
    i = k.i
    R,f,q = D.retained(i,k.retained)
    # ell is the perpendicular coordinate of the unscaled spatial
    # normal in the released plane. It survives clearing all other old walls.
    d = D.diagonal(D.chain[i],j)
    ell = f[j]/d.root()
    b = 1-q-I(*w.cell.foreign)+ell**2
    if b.u<=0:
        raise ArithmeticError('Invalid corner',w.cell,j,b)
    c = I(lo(max(Z,b.l)),hi(min(O,b.u)))
    g = min(S,low(ell.l/c.u))
    s = low(w.height.l/(w.cell.z1*c.u))
    return g,s,low(c.l),up(c.u)


def quad_loss(s,t,g):
    a = S*S-g*g
    return isqrt((a*S**3)//(S*(a+s*s+t*t)+2*s*t*g))+1


def common_loss(s,t,g,k):
    # Disjoint pair. Uniform bound in (10) and the bound using heights.
    a = max(s,t)
    u = min(s,t)
    l = isqrt(S*S*(S-k)//(3*(S+k)))+1
    if g is None:
        return min(l,(S*S//a)+1) if a else l
    if g<=S:
        return 0
    return min(l,isqrt((g*g-S*S)*S**4//(g*a+S*u)**2)+1)


def projective(loss,k,T):
    if loss>=S:
        return 0
    a = (S+k)*isqrt(S*S*(S-loss)//(S+loss))//S
    b = (S+k)*(S-loss)//max(1,T)
    return max(a,b)

def coupled_sum(norm,k,minimum):
    # P >= (norm / S)^2 and min(X_i,X_j) >= minimum/S.
    # The smallest admissible sum is attained by the largest imbalance.
    if norm==0 or minimum*S<=k*norm:
        return (S+k)*norm//S
    if 2*minimum*minimum*S>=(S+k)*norm*norm:
        return 2*minimum
    return ((S+k)*minimum+isqrt((S*S-k*k)*(norm*norm-minimum*minimum)))//S


class Polygon:
    def __init__(self,D):
        self.D = D
        self.K = [[low(v.l) for v in row] for row in D.K]
        self.shadow = {}
        self.hot = getattr(D,'angle',False)

    def terms(self,u,j):
        h = (u,j)
        if h not in self.shadow:
            self.shadow[h] = axis(self.D,u.wall,j)
        return self.shadow[h]

    @lru_cache(32768)
    def residual(self,i,j,E,F):
        D = self.D
        C = D.inverse(D.chain[i]&D.chain[j])
        from compact_wall import angle
        v = sum((angle(m)*angle(n)*C[a][b] for a,m in E for b,n in F),I(0))
        return low(v.l),up(v.u)

    def interval(self,u,v):
        a,b = u.gap(v)
        if b<0:
            return None
        lower = max(0,(S*a)//max(1,u.Z*v.Z))
        upper = None if u.z*v.z==0 else -((-S*b)//(u.z*v.z))
        if u.common_axis:
            from compact_wall import hi,lo
            # gap() is the native product. On one foreign axis the
            # difference from the actual product is known as well.
            shift = low(lo(u.P*v.P)) if u.P and v.P else 0
            ceiling = up(hi(u.Q*v.Q)) if u.Q and v.Q else 0
        else:
            shift,ceiling = 0,0
        if u.common_axis or not (u.Q and v.Q):
            # Restrict to the complete spectrum, with an open-ended tail.
            from compact_wall_pairs import spectrum
            L,H = spectrum()[-1]
            bands = [(0,0),*spectrum()[:-1],(L,None)]
            bands = [(x+shift,y+ceiling if y is not None else None) for x,y in bands]
            allowed = [(x,y) for x,y in bands if (y is None or y>=lower)
                       and (upper is None or x<=upper)]
            if not allowed:
                return None
            lower = max(lower,allowed[0][0])
            B = allowed[-1][1]
            if B is not None:
                upper = min(B,upper) if upper is not None else B
        return lower,upper

    def lower(self,u,v):
        return self.metrics(u,v)[0]

    def metrics(self,u,v):
        """Return an exact lower bound for X_i+X_j, or -1 for impossible."""
        i,j = u.i,v.i
        k = self.K[i][j]
        if u.sig==v.sig and u.allowed&(1<<j) and v.allowed&(1<<i):
            return 0,0
        R = self.interval(u,v)
        if R is None:
            return -1,0
        l,h = R
        a,s,b,B = self.terms(u,j)
        e,t,c,C = self.terms(v,i)
        u0,v0 = self.residual(i,j,u.wall.cell.kind.retained,v.wall.cell.kind.retained)
        g = (l+u0)*S*S//(B*C)
        G = -((-(h+v0)*S*S)//(b*c)) if b*c and h is not None else None
        # For genuine data the released two-face has no ideal vertex.
        if g==G==S:
            return -1,0
        extra = discretize(near_angle(a)+near_angle(e))
        T = max(u.T,v.T)
        if self.hot:
            from compact_polygon_sector import sector
            cosine = min(S-1,up(self.D.K[i][j].u))
            cost = extra//(S//2)*(S//2)
            count = max(i,j)+1
            num = count if count<=getattr(self.D,'light',0) else 0
            opt = (num,self.D.r+1,up(self.D.E))
        value = 3*S
        norm = S
        loss = 0
        if g<S:
            P = radius(k,4,extra,discretize(g))
            L = quad_loss(s,t,g)
            loss = L
            norm = max(isqrt(P*S),isqrt(S*S*(S-L)//(S+L)))
            value = max(projective(L,k,T),(S+k)*norm//S)
            if self.hot:
                tip = max(t for t in (0,S//2,7*S//10,4*S//5,9*S//10,19*S//20) if t<=g)
                value = max(value,sector(k,cosine,4,tip,cost,*opt))
        if G is None or G>S:
            P = radius(k,5,extra)
            L = common_loss(s,t,G,k)
            loss = max(loss,L)
            z = max(isqrt(P*S),isqrt(S*S*(S-L)//(S+L)))
            price = max(projective(L,k,T),(S+k)*z//S)
            if self.hot:
                price = max(price,sector(k,cosine,5,0,cost,*opt))
            value = min(value,price)
            norm = min(norm,z)
        left,right = low(max(u.wall.low[i],v.wall.low[i])),low(max(u.wall.low[j],v.wall.low[j]))
        value = max(value,coupled_sum(norm,k,min(left,right)))
        # Use separate lower and upper endpoints of K to ensure an
        # outward bound in the weighted comparison.
        cap = min(S,up(self.D.K[i][j].u))
        if u.T>=v.T:
            a,b,r = u.T,v.T,right
        else:
            a,b,r = v.T,u.T,left
        if loss<S and a*S>k*b:
            value = max(value,((S*S-cap*cap)*(S-loss)+(a-b)*(S+k)*r)//(a*S-k*b))
        if hasattr(self.D,'prefix_cap') and norm*norm>=up(self.D.prefix_cap[max(i,j)])*S:
            return -1,0
        if value>=2*S:
            return -1,0
        return value,norm
