"""Propagate the full contact spectrum between distance intervals.

The radical evaluation and the two one-sided quadratic tests use integer
arithmetic only, with outward rounding at the indicated fixed scale.
"""
from math import isqrt
from functools import lru_cache
from itertools import combinations
from fractions import Fraction as Q

from compact_wall import I,Range,S,Z,O,low,up,lo,hi,angle
from compact_wall_pairs import Faces,mask_range,compact,spectrum
from compact_wall_refine import Refine


def ceil(n,d=S):
    return -((-n)//d)


class Coeff:
    def __init__(self,D,k,w):
        self.i = k.i
        rho,f,q = D.retained(self.i,k.retained)
        self.rho = compact(rho)
        self.f = tuple(compact(h) for h in f)
        self.beta = tuple((j,*compact(angle(m))) for j,m in k.retained)
        self.d = compact(D.d[k.i])
        self.c = max(0,low(1-q.u-w[1])),up(1-q.l-w[0])
        self.cuts = k.cuts
        self.prefix = low(lo(w[0])),up(hi(w[1]))
        assert self.c[1]>0

    def upper(self,z):
        return self.d[1]-self.c[0]*z*z//(S*S)

    def lower(self,z):
        return max(0,self.d[0]-ceil(self.c[1]*z*z,S*S))


def product_bounds(u,v):
    # Coefficients of F_i . V_j(z) on the retained positions of j.
    L = sum(u.f[m][0]*b for m,b,h in v.beta)
    H = sum(u.f[m][1]*h for m,b,h in v.beta)
    return L//S,ceil(H)


def strip_at(C,u,v,t,prod,upward):
    # (P,L) where V_i . V_j = P + z_i L, at z_j=t.
    # For any *actual* z_i that product increases with z_j.
    # If t extends beyond the largest feasible z_j, clipping
    # the possibly negative coefficient below by zero gives
    # a valid upper bound on the full product there.
    i,j = u.i,v.i
    if upward:
        a = max(0,S*S-v.rho[0]*t)
        return C[1]+ceil(v.f[i][1]*t),ceil(a*u.f[j][1]+prod[1]*S*t,S*S)
    a = max(0,S*S-v.rho[1]*t)
    return C[0]+v.f[i][0]*t//S,(a*u.f[j][0]+prod[0]*S*t)//(S*S)


def solve(P,L,d,c,H,upper):
    # H (d S^2 - c z^2) = (P S + L z)^2. Nonnegative P,L,H.
    # Rounding d,H upward and c,P,L downward gives an upper root.
    A,B,C = H*c+L*L,P*L*S,(H*d-P*P)*S*S
    if C<0:
        return -1 if upper else 0
    if not A:
        return None if upper else 0
    return (isqrt(B*B+A*C)-B)//A+int(upper)


class Strip:
    def __init__(self,D):
        self.D = D
        self.C = tuple(tuple(compact(x) for x in row) for row in D.C)
        self.single = D.n==D.r+1
        self.angles = ((0,0),*spectrum())
        self.stats = [0,0,0]

    @lru_cache(65000)
    def geom(self,k,foreign):
        return Coeff(self.D,k,foreign)

    @lru_cache(180000)
    def ends(self,u,v,x,y):
        prod = product_bounds(u,v)
        C = self.C[u.i][v.i]
        return (*strip_at(C,u,v,x,prod,False),*strip_at(C,u,v,y,prod,True))

    def pair(self,u,v,x,X,y,Y):
        # x..X and y..Y contain z_i and z_j respectively.
        self.stats[0] += 1
        if u.i in v.cuts and v.i in u.cuts:
            # Works even for partially overlapping high-label bands.
            return x,X,y,Y
        a,A,b,B = u.lower(X),u.upper(x),v.lower(Y),v.upper(y)
        if A<=0 or B<=0:
            return
        p,l,P,L = self.ends(u,v,y,Y)
        cap = (isqrt(A*B)+1-p)*S-x*l
        if cap<0:
            return
        lower = max(0,((isqrt(a*b)-P)*S-X*L)*S//max(1,X*Y))
        upper = ceil(cap*S,x*y) if x*y else None
        # Either an actual contact, or a native product with
        # nonnegative exterior contribution in a known interval.
        a0 = u.prefix[0]*v.prefix[0]//S if self.single else 0
        b0 = ceil(u.prefix[1]*v.prefix[1])
        low0 = max(a0,lower)
        high0 = upper
        last = self.angles[-1][0]
        if low0<a0+last:
            for g,h in self.angles:
                if h+b0>=low0:
                    low0 = max(low0,a0+g)
                    break
        if high0 is not None and high0<a0+last:
            if high0<a0:
                return
            for g,h in reversed(self.angles):
                if g+a0<=high0:
                    high0 = min(high0,b0+h)
                    break
        if high0 is not None and high0<low0:
            return
        t,r,T,R = self.ends(v,u,x,X)
        def reduce(z,w,u,p,l,P,L,x,X,b,B):
            if z==w:
                return z,w
            m = solve(p,l+low0*x//S,u.d[1],u.c[0],B,True)
            if m is not None and m<w:
                w = m
            if high0 is not None:
                z = max(z,solve(P,L+ceil(high0*X),u.d[0],u.c[1],b,False))
            return z,w
        e,E = reduce(x,X,u,p,l,P,L,y,Y,b,B)
        f,F = reduce(y,Y,v,t,r,T,R,x,X,a,A)
        if e<=E and f<=F:
            return e,E,f,F

    def bundle(self,cells,count=6):
        coeff = [self.geom(r.kind,r.foreign) for r in cells]
        lines = [(low(c.z0),up(c.z1)) for c in cells]
        for _ in range(count):
            old = list(lines)
            for i,j in combinations(range(len(cells)),2):
                c = self.pair(coeff[i],coeff[j],*lines[i],*lines[j])
                if not c:
                    self.stats[1] += 1
                    return
                lines[i],lines[j] = c[:2],c[2:]
            if lines==old:
                break
        out = []
        for c,(x,X) in zip(cells,lines):
            a,b = max(c.z0,Q(x,S)),min(c.z1,Q(X,S))
            if a>b:
                self.stats[1] += 1
                return
            if a>c.z0 or b<c.z1:
                self.stats[2] += 1
                out.append(Range(c.kind,a,b,c.foreign))
            else:
                out.append(c)
        return tuple(out)


class Contract:
    """Apply all the pair tests before rational box subdivision."""
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.contact = self.D.contact

    def eliminate(self,cells,level=0):
        tightened = self.contact.bundle(cells)
        if not tightened:
            return True
        return super().eliminate(tightened,level)


class LocalRefine(Contract,Refine):
    pass


class ContractedFaces(Faces):
    """Retaining common z on every pair before considering child cells."""
    def __init__(self,D,split,steps,pools=None):
        super().__init__(D,split,steps,pools)
        self.contact = D.contact
        self.trial = (pools is None)

    def reduce(self,masks,rounds):
        if masks is None:
            return None
        C = self.contact
        D = self.D
        data = [[C.geom(u.wall.cell.kind,u.wall.cell.foreign) for u in states]
                for states in self.states]
        cell = [[(u.z,u.Z) for u in states] for states in self.states]
        for _ in range(rounds):
            updates = 0
            for i,j in combinations(D.old,2):
                right = {}
                for a in mask_range(masks[i]):
                    x,X = cell[i][a]
                    a0,b0 = X+1,x-1
                    for b in mask_range(self.links[i][j][a]&masks[j]):
                        y,Y = cell[j][b]
                        out = C.pair(data[i][a],data[j][b],x,X,y,Y)
                        if not out:
                            self.links[i][j][a] ^= 1<<b
                            self.links[j][i][b] ^= 1<<a
                            updates += 1
                            continue
                        e,E,f,F = out
                        a0,b0 = min(a0,e),max(b0,E)
                        if b in right:
                            l,h = right[b]
                            f,F = min(l,f),max(h,F)
                        right[b] = f,F
                    if a0<=b0 and (a0>x or b0<X):
                        cell[i][a] = a0,b0
                        updates += 1
                for b,p in right.items():
                    if cell[j][b]!=p:
                        cell[j][b] = p
                        updates += 1
            if not updates:
                break
            masks = self.prune(masks)
            if not masks:
                return None
        return masks

    def paths(self,masks,rounds=5):
        masks = super().paths(masks,rounds)
        if not masks:
            return None
        masks = self.reduce(masks,getattr(self.D,'strips',2))
        return super().paths(masks,rounds)

    def proof(self,A,budget=50000,refiner=None):
        if not getattr(self.D,'branch_contract',False):
            return super().proof(A,budget,refiner)
        D = self.D
        assert refiner
        C = self.contact
        counters = [0,0,0,0]
        def rec(A,depth):
            counters[0] += 1
            D.emit('branches',counters,C.stats,refiner.trials,depth)
            if counters[0]>budget:
                print('visit budget reached',budget,flush=True)
                return False
            A = self.prune(A)
            if not A:
                counters[1] += 1
                return True
            common = self.bounds(A)
            base = self.active_rows(A)
            selected = [self.states[i][m.bit_length()-1] for i,m in enumerate(A)
                        if not m&(m-1)]
            cells = tuple(u.wall.cell for u in selected)
            if len(cells)>1:
                changed = C.bundle(cells)
                if not changed:
                    counters[1] += 1
                    return True
                chosen = []
                for c,t,u in zip(cells,changed,selected,strict=True):
                    if t.z1-t.z0 < (c.z1-c.z0)*Q(2,3):
                        w = refiner.state(t)
                        counters[3] += 1
                        if not w:
                            return True
                        base.extend(w.wall.rows)
                        chosen.append(w)
                    else:
                        chosen.append(u)
                selected = chosen
                cells = changed
            target = D.E
            if D.estimate(common+base,self.steps,target)>=target or self.projected_price(A,common)>=target:
                counters[2] += 1
                return True
            for u,v in combinations(selected,2):
                extra = refiner.joint(u,v)
                if extra is None:
                    counters[1] += 1
                    return True
                base.extend(extra)
            if D.estimate(common+base,self.steps,target)>=target:
                counters[2] += 1
                return True
            free = [i for i,m in enumerate(A) if m&(m-1)]
            if not free:
                if refiner.proof(selected):
                    counters[2] += 1
                    return True
                print('candidate cell',self.describe(A),flush=True)
                return False
            i = min(free,key=lambda i:(A[i].bit_count(),i))
            choices = []
            for k in mask_range(A[i]):
                M = self.around(A,i,k)
                if not all(M):
                    continue
                w = self.states[i][k]
                if cells and not C.bundle(cells+(w.wall.cell,),3):
                    continue
                rows = self.bounds(M)+base+list(w.wall.rows)
                if D.estimate(rows,min(self.steps,26),target)>=target:
                    continue
                for v in selected:
                    extra = refiner.joint(v,w)
                    if extra is None:
                        rows = None
                        break
                    rows.extend(extra)
                if rows is not None:
                    score = D.estimate(rows,min(38,self.steps),target)
                    if score<target:
                        choices.append((score,k))
            choices.sort()
            return all(rec(self.around(A,i,k),depth+1) for s,k in choices)

        A = self.paths(A)
        if getattr(D,'linkpasses',0):
            A = self.link_costs(A,refiner,D.linkpasses)
        if A and getattr(D,'bisections',0):
            self,A = self.bisect(A,refiner,D.bisections)
        ok = A is None or rec(A,0)
        print('refinement checks, conflicts, cost, depth',refiner.trials,refiner.conflict,
              refiner.done,refiner.deepest,flush=True)
        print(D.kind,'cap',str(D.E),'covered',ok,'calls, conflicts, price, contracted',counters,flush=True)
        return ok
