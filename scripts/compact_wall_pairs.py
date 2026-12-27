"""Joint supports of native opposite walls at one compact farthest vertex."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from compact_wall import Local,I,S,O,Z,H,angle,weight,lo,hi,up,low,initial_pools


def compact(v):
    return low(v.l),up(v.u)


@lru_cache(None)
def spectrum():
    return tuple(compact(angle(m)) for m in range(3,25))


class State:
    def __init__(self,D,w,Y):
        self.wall = w
        self.common_axis = D.n==D.r+1
        k = w.cell.kind
        self.i = k.i
        self.sig = tuple(sorted(k.retained+(((k.i,k.label),) if k.label else ())))
        self.forced = sum(1<<j for j in w.forced)
        self.allowed = sum(1<<j for j in w.possible)
        self.P,self.Q = w.cell.foreign
        self.z,self.Z = low(w.cell.z0),up(w.cell.z1)
        self.s,self.t = compact(w.height)
        self.A = tuple(compact(x) for x in w.native)
        self.beta = tuple((j,*compact(b)) for j,b in w.beta)
        self.residual = tuple(compact(f) for f in D.retained(self.i,k.retained)[1])
        self.T = min(S,up(w.height.u/D.R[self.i].l))
        self.required = tuple(low(y.l/w.height.u) for y in w.axis)
        self.costs = tuple(first(Y0,w.rows) for Y0 in Y)

    def products(self,v):
        # Native product written as v.omega_i + z * sum f_k beta'_k.
        a,b = v.A[self.i]
        u,V = 0,0
        for k,r,t in v.beta:
            l,h = self.residual[k]
            u += l*r
            V += h*t
        return a*S+(self.z*u)//S,b*S-((-self.Z*V)//S)

    def gap(self,v):
        a,b = self.products(v)
        x,y = v.products(self)
        return self.s*v.s-min(b,y),self.t*v.t-max(a,x)

    def match(self,v):
        if self.sig==v.sig and self.allowed&(1<<v.i) and v.allowed&(1<<self.i):
            if self.P<=v.Q and v.P<=self.Q:
                return True
        if self.forced&v.forced:
            return False
        if self.required[v.i]>v.T or v.required[self.i]>self.T:
            return False
        g,G = self.gap(v)
        if G<0:
            return False
        L,U = self.z*v.z,self.Z*v.Z
        if self.Q and v.Q:
            if not self.common_axis:
                return True
            g -= -((-U*up(hi(self.Q*v.Q)))//S)
            G -= L*low(lo(self.P*v.P))//S
            if G<0:
                return False
        if g<=0:
            return True
        if U<=0 or G>=L:
            return True
        if 2*G<L:
            return False
        # The last interval includes all larger contact labels.
        g0,g1 = (g*S)//U,-((-G*S)//L)
        bands = spectrum()
        if g1>=bands[-1][0]:
            return True
        return any(g1>=l and g0<=h for l,h in bands)


def first(Y,rows):
    return max((min((b*v//u for u,v in zip(y,Y) if u>0),default=5*S)
                for y,b in rows if b>0),default=0)


def mask_range(mask):
    while mask:
        w = mask&-mask
        yield w.bit_length()-1
        mask ^= w



def shrink_pools(D,split,steps):
    # Compute cheap mandatory inequalities before forming pairs of
    # wall cells. Every pass leaves every possible component lift.
    pools = []
    for i in D.old:
        pool = []
        for r in D.ranges(i,split):
            w = D.make(r)
            if w is not None:
                w.rows = D.all_rows(w)
                if D.estimate(w.rows,16,D.E)<D.E:
                    pool.append(w)
        pools.append(pool)
        D.emit('axis',i,len(pool))
        if not pool:
            return [[] for _ in D.old]
    D.emit('coarse',list(map(len,pools)),force=True)
    for rnd in range(4):
        lower = [max(min(low(w.low[j]) for w in p) for p in pools) for j in D.old]
        rows = [(tuple(up(t.u) for t in D.axes[i]),b) for i,b in enumerate(lower)]
        for i,j in D.interactions:
            if (not any(j in w.possible for w in pools[i])
                    or not any(i in w.possible for w in pools[j])):
                rows.append(D.pair_line(i,j))
        if D.estimate(rows,steps,D.E)>=D.E:
            return [[] for _ in D.old]
        prior = list(map(len,pools))
        for i in D.old:
            pools[i] = [w for w in pools[i] if D.estimate(rows+list(w.rows),steps,D.E)<D.E]
            if not pools[i]:
                return [[] for _ in D.old]
        if prior==list(map(len,pools)):
            break
    D.emit('early',list(map(len,pools)),force=True)
    return pools


class Pairs:
    def __init__(self,D,split,steps,pools=None):
        self.D,self.steps = D,steps
        if pools is None:
            pools = shrink_pools(D,split,steps) if getattr(D,"shrink",False) else initial_pools(D,split)
        self.Y = [y for _,y in D.axis_targets()]
        self.states = [[State(D,w,self.Y) for w in pool] for pool in pools]
        if all(self.states):
            lower = [max(min(u.costs[k] for u in pool) for pool in self.states) for k in range(len(self.Y))]
            rows = list(zip(self.Y,lower))
            self.states = [[u for u in pool if D.estimate((*rows,*u.wall.rows),min(steps,15),D.E)<D.E]
                           for pool in self.states]
        self.full = tuple((1<<len(pool))-1 for pool in self.states)
        self.links = [[None for j in D.old] for i in D.old]
        for i in D.old:
            self.links[i][i] = [1<<k for k in range(len(self.states[i]))]
        for i,j in combinations(D.old,2):
            p,q = self.states[i],self.states[j]
            A = [0]*len(p)
            B = [0]*len(q)
            for k,u in enumerate(p):
                for l,v in enumerate(q):
                    if u.match(v):
                        A[k] |= 1<<l
                        B[l] |= 1<<k
            self.links[i][j] = A
            self.links[j][i] = B

    def prune(self,masks):
        D = self.D
        active = list(masks)
        while True:
            before = list(active)
            for i in D.old:
                if not active[i]:
                    return None
                for j in D.old:
                    if i==j:
                        continue
                    active[i] = sum(1<<k for k in mask_range(active[i])
                                    if self.links[i][j][k]&active[j])
                    if not active[i]:
                        return None
            if before==active:
                return tuple(active)

    @lru_cache(8192)
    def minimum(self,i,mask):
        return tuple(min(L) for L in zip(*(self.states[i][k].costs for k in mask_range(mask))))

    def bounds(self,masks):
        b = [0]*len(self.Y)
        for i,m in enumerate(masks):
            a = self.minimum(i,m)
            b = [max(u,v) for u,v in zip(b,a)]
        return [(y,c) for y,c in zip(self.Y,b) if c]

    def energy(self,masks,more=()):
        return self.D.estimate(self.bounds(masks)+list(more),self.steps,self.D.E)

    def around(self,masks,i,k):
        return tuple(m&self.links[i][j][k] for j,m in enumerate(masks))

    def only(self,masks,i,k,deep=False):
        w = self.states[i][k]
        A = self.around(masks,i,k)
        if not all(A):
            return O
        if deep:
            A = self.prune(A)
            if A is None:
                return O
        return self.energy(A,w.wall.rows)

    def progress(self,masks):
        return [m.bit_count() for m in masks] if masks else []

    def passes(self,rounds,deep=0,show=0):
        D = self.D
        A = self.full
        b = Z
        print(D.kind,'raw',self.progress(A),flush=True)
        for r in range(rounds):
            start = A
            A = self.prune(A)
            if not A:
                return D.E,None
            b = max(b,self.energy(A))
            print('step',r,'consistent',self.progress(A),'common',float(b),flush=True)
            if b>=D.E:
                return D.E,None
            costs = []
            for i,mask in enumerate(A):
                vals = [(self.only(A,i,k,deep),k) for k in mask_range(mask)]
                vals.sort()
                if vals[0][0]>=D.E:
                    return D.E,None
                costs.append(vals)
                if show and r==0:
                    print(i+1,[(round(float(t),4),self.states[i][k].sig) for t,k in vals[:show]],flush=True)
            b = max(b,max(L[0][0] for L in costs))
            A = tuple(sum(1<<k for t,k in L if t<D.E) for L in costs)
            print('floors',[round(float(L[0][0]),6) for L in costs],flush=True)
            if A==start:
                break
        return b,A

from math import isqrt


def projection_price(gram,prices,steps=32):
    # Nonnegative multipliers of unit-vector comparisons. For upper
    # correlations, entrywise upper bounds suffice at nonnegative weights.
    residual = [b*S for b in prices]
    multipliers = [0]*len(prices)
    score = 0
    for _ in range(steps):
        best = 0
        for i,r in enumerate(residual):
            k = max(-multipliers[i],(r+S//2)//S)
            v = k*(2*r-S*k)
            if v>best:
                best,j,d = v,i,k
        if not best:
            break
        multipliers[j] += d
        score += best
        residual = [a-d*t for a,t in zip(residual,gram[j])]
    return Q(score,S**3)


def group_min(rows,I,J):
    best = 4*S
    for k in mask_range(I):
        for value,mask in rows[k]:
            if value>=best:
                break
            if mask&J:
                best = value
                break
    return best


def link_prices(u,v):
    # The one-sided projection (3a) for a plane height u and lower
    # shadow v. The loss is 1/(1 + u^2 + v^2/(1-v^2)).
    if v>=S:
        return S
    b = S*S-v*v
    a = (S*S+u*u)*b+S*S*v*v
    c = isqrt(S**4*b//a)+1
    if c>=S:
        return 0
    return isqrt(S*S*(S-c)//(S+c))

@lru_cache(65536)
def chord(D,i,j,p,left,right):
    # The chord of the allowed arc of P_ij>=p^2 in the two-axis cone.
    # All angles, radii, intercepts and coefficients have scale S.
    if p<=0 or max(left,right)>=p:
        return None
    k = low(D.K[i][j].l)
    a = max(left,k*p//S)
    b = max(right,k*p//S)
    def edge(x):
        return (k*x+isqrt((S*S-k*k)*(p*p-x*x)))//S
    u,v = edge(a)-b,edge(b)-a
    if min(u,v)<=0:
        return None
    Y = tuple(-((-(u*x+v*y))//S) for x,y in zip(D.line_axes[i],D.line_axes[j]))
    return Y,(u*a+v*b+u*v)//S


def chord_rows(D,bounds,powers):
    # These lower bounds are from upper-rounded old-normal coefficients.
    # Subtract the total rounding error using 0<=a_i<1.
    c = dict(bounds)
    m = [max(0,c.get(D.line_axes[i],0)-D.axis_errors[i]) for i in D.old]
    rows = []
    for i,j,p in powers:
        r = chord(D,i,j,p,m[i],m[j])
        if r:
            rows.append(r)
    return rows

class Faces(Pairs):
    def __init__(self,D,split,steps,pools=None):
        super().__init__(D,split,steps,pools)
        from compact_polygon import Polygon
        polygon = Polygon(D)
        self.lines = {}
        self.powers = {}
        st = D.axis_targets()[:D.r+len(D.bonds)]
        self.gram = [[min(S,max(up(D.K[a][b].u) for a in I for b in J)) for J,y in st] for I,x in st]
        self.errors = [sum(z-low(D.axes[i][k].l) for k,z in enumerate(self.Y[i])) for i in D.old]
        D.line_axes = self.Y[:D.r]
        D.axis_errors = self.errors
        for a,(i,j) in enumerate(D.interactions):
            idx = a+D.r
            Y = self.Y[idx]
            from check_compact_projection import J_lower
            minimum = low(lo(J_lower(D.K[i][j].l**2)))
            lines,pr = [],[]
            for k,u in enumerate(self.states[i]):
                by_price,by_norm = {},{}
                for l in mask_range(self.links[i][j][k]):
                    v = self.states[j][l]
                    b,norm = polygon.metrics(u,v)
                    if b<0:
                        self.links[i][j][k] ^= 1<<l
                        self.links[j][i][l] ^= 1<<k
                    else:
                        t = max(b,u.costs[idx],v.costs[idx],
                                max(u.costs[i],v.costs[i])+max(u.costs[j],v.costs[j]))
                        by_price[t] = by_price.get(t,0)|(1<<l)
                        if b:
                            norm = max(norm,minimum,link_prices(polygon.terms(u,j)[1],u.required[j]),
                                       link_prices(polygon.terms(v,i)[1],v.required[i]))
                        by_norm[norm] = by_norm.get(norm,0)|(1<<l)
                pr.append(sorted(by_norm.items()))
                lines.append(sorted(by_price.items()))
            self.lines[i,j] = idx,lines
            self.powers[i,j] = pr

    @lru_cache(65536)
    def bond_min(self,i,j,I,J):
        best = 4*S
        for k in mask_range(I):
            for value,mask in self.lines[i,j][1][k]:
                if value>=best:
                    break
                if mask&J:
                    best = value
                    break
        # An empty pair marginal rules out this conditional assignment.
        return best

    def bounds(self,masks):
        b = [0]*len(self.Y)
        for i,m in enumerate(masks):
            b = [max(u,v) for u,v in zip(b,self.minimum(i,m))]
        for (i,j),(k,_) in self.lines.items():
            b[k] = max(b[k],self.bond_min(i,j,masks[i],masks[j]))
        rows = [(y,c) for y,c in zip(self.Y,b) if c]
        if getattr(self.D,'chords',False) and max(b)<=2*S:
            powers = ((i,j,self.power_min(i,j,masks[i],masks[j])) for i,j in self.D.interactions)
            rows += chord_rows(self.D,rows,powers)
        return rows

    @lru_cache(65536)
    def power_min(self,i,j,I,J):
        return group_min(self.powers[i,j],I,J)

    def projected_price(self,masks,common):
        # Conditional lower bounds for directions from mandatory projections.
        minima = dict(common)
        p = [max(0,minima.get(self.Y[i],0)-self.errors[i]) for i in self.D.old]
        for i,j in self.D.bonds:
            p.append(max(p[i],p[j],self.power_min(i,j,masks[i],masks[j])))
        return projection_price(self.gram,p)

    def energy(self,masks,more=()):
        c = self.bounds(masks)
        return max(self.D.estimate(c+list(more),self.steps,self.D.E),self.projected_price(masks,c))

    def active_rows(self,A):
        r = {}
        for i,m in enumerate(A):
            if m and not m&(m-1):
                u = self.states[i][m.bit_length()-1]
                r[u.sig] = u.wall.rows
        return list(dict.fromkeys(row for block in r.values() for row in block))

    def describe(self,A):
        records = []
        for i,m in enumerate(A):
            if m and not m&(m-1):
                u = self.states[i][m.bit_length()-1]
                records.append((i,u.sig,round(u.z/S,7),round(u.Z/S,7),
                                str(u.P),str(u.Q)))
            else:
                records.append(m.bit_count())
        return records

    def proof(self,A,budget=50000,refiner=None):
        D = self.D
        counters = [0,0,0]
        def rec(A,depth):
            counters[0] += 1
            D.emit('nodes',counters,refiner.trials if refiner else 0,depth)
            if counters[0] in (100,5000):
                D.emit('pattern',self.describe(A),force=True)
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
            if refiner:
                for u,v in combinations(selected,2):
                    extra = refiner.joint(u,v)
                    if extra is None:
                        counters[1] += 1
                        return True
                    base.extend(extra)
            target = D.E
            b = D.estimate(common+base,self.steps,target)
            if b<target and (depth<=2 or not base):
                b = max(b,self.projected_price(A,common))
            if b>=target:
                counters[2] += 1
                return True
            remaining = [i for i,m in enumerate(A) if m&(m-1)]
            if not remaining:
                b = D.estimate(common+base,max(200,self.steps),target)
                if b>=target:
                    counters[2] += 1
                    return True
                if refiner and refiner.proof([self.states[j][m.bit_length()-1] for j,m in enumerate(A)]):
                    counters[2] += 1
                    return True
                print('candidate cell',self.describe(A),'price',float(b),
                      'projections',[round(v/S,5) for y,v in common],flush=True)
                return False
            i = min(remaining,key=lambda i:(A[i].bit_count(),i))
            # Integral local lift. In an actual chamber one of the
            # distance cells in this direction has to carry its mass.
            todo = []
            for k in mask_range(A[i]):
                M = self.around(A,i,k)
                if not all(M):
                    continue
                w = self.states[i][k]
                rows = self.bounds(M)+base+list(w.wall.rows)
                if refiner:
                    for v in selected:
                        extra = refiner.joint(v,w)
                        if extra is None:
                            rows = None
                            break
                        rows.extend(extra)
                    if rows is None:
                        continue
                score = D.estimate(rows,min(35,self.steps),target)
                if score<target:
                    todo.append((score,k))
            if not todo:
                counters[2] += 1
                return True
            if len(todo)==1:
                return rec(self.around(A,i,todo[0][1]),depth+1)
            todo.sort()
            for u,k in todo:
                if not rec(self.around(A,i,k),depth+1):
                    return False
            return True
        A = self.paths(A)
        if getattr(D,'linkpasses',0):
            A = self.link_costs(A,refiner,D.linkpasses)
        if A and getattr(D,'bisections',0):
            self,A = self.bisect(A,refiner,D.bisections)
        ok = (A is None) or rec(A,0)
        if refiner:
            print('refinement checks, conflicts, cost, depth',refiner.trials,refiner.conflict,
                  refiner.done,refiner.deepest,flush=True)
        print(D.kind,'cap',str(D.E),'covered',ok,'calls, empty, cost',counters,flush=True)
        return ok

    def bisect(self,masks,refiner,rounds):
        # Refine unbounded dotted distances only. All contacts in a
        # possibly shared wall retain their original label classes.
        D = self.D
        cls = type(self)
        parent = self
        for d in range(rounds):
            if not masks:
                break
            pools = [[] for _ in D.old]
            lower = parent.bounds(masks)
            used = []
            for i,mask in enumerate(masks):
                prev = []
                for k in mask_range(mask):
                    w = parent.states[i][k].wall
                    r = w.cell
                    child = []
                    if r.kind.label==-1 and r.z0<r.z1:
                        for t in r.split():
                            s = D.make(t)
                            if s:
                                s.rows = D.all_rows(s)
                                child.append(s)
                    else:
                        child.append(w)
                    for z in child:
                        if D.estimate(lower+list(z.rows),self.steps,D.E)<D.E:
                            pools[i].append(z)
                            prev.append(k)
                used.append(prev)
            if not all(pools):
                return parent,None
            T = cls(D,1,self.steps,pools)
            for i in D.old:
                mapping = {id(w):p for w,p in zip(pools[i],used[i],strict=True)}
                used[i] = [mapping[id(u.wall)] for u in T.states[i]]
            for i,j in combinations(D.old,2):
                for k,a in enumerate(used[i]):
                    L = parent.links[i][j][a]
                    for l in mask_range(T.links[i][j][k]):
                        if not L&(1<<used[j][l]):
                            T.links[i][j][k] ^= 1<<l
                            T.links[j][i][l] ^= 1<<k
            b,masks = T.passes(3)
            masks = T.paths(masks)
            D.emit('bisected',d,T.progress(masks),float(b),force=True)
            if D.linkpasses:
                masks = T.link_costs(masks,refiner,1)
            parent = T
        return parent,masks

    def paths(self,masks,rounds=5):
        if not masks:
            return None
        D = self.D
        for rnd in range(rounds):
            changes = 0
            for i,j in combinations(D.old,2):
                for k in mask_range(masks[i]):
                    U = self.around(masks,i,k)
                    for l in mask_range(U[j]):
                        if any(not (m&self.links[j][t][l]) for t,m in enumerate(U) if t!=i and t!=j):
                            self.links[i][j][k] ^= 1<<l
                            self.links[j][i][l] ^= 1<<k
                            changes += 1
            masks = self.prune(masks)
            if not masks:
                return None
            if changes==0:
                break
        return masks

    def link_costs(self,masks,refiner,rounds=3):
        if not masks:
            return None
        D = self.D
        for rnd in range(rounds):
            changes = 0
            considered = 0
            # Check one direction of minimum current support against all others,
            # plus every old bond. Every such comparison is necessary separately.
            anchor = min(D.old,key=lambda i:masks[i].bit_count())
            spoke = {tuple(sorted((anchor,j))) for j in D.old if j!=anchor}
            pairs = sorted(set(D.bonds)|spoke)
            if getattr(D,'limit_pairs',0):
                pairs = [t for t in pairs if t in spoke or
                         masks[t[0]].bit_count()*masks[t[1]].bit_count()<=D.limit_pairs]
            for i,j in pairs:
                for k in mask_range(masks[i]):
                    U = self.around(masks,i,k)
                    u = self.states[i][k]
                    for l in mask_range(U[j]):
                        considered += 1
                        V = self.around(U,j,l)
                        if all(V):
                            v = self.states[j][l]
                            common = self.bounds(V)
                            rows = common+list(u.wall.rows)+list(v.wall.rows)
                            if D.estimate(rows,min(24,self.steps),D.E)<D.E:
                                if self.projected_price(V,common)<D.E:
                                    if refiner is None:
                                        continue
                                    more = refiner.joint(u,v)
                                    if more is not None and D.estimate(rows+list(more),self.steps,D.E)<D.E:
                                        continue
                        self.links[i][j][k] ^= 1<<l
                        self.links[j][i][l] ^= 1<<k
                        changes += 1
                D.emit('conditioned',rnd,considered,changes)
            masks = self.paths(masks)
            D.emit('support',self.progress(masks),rnd,considered,changes,force=True)
            if not masks or not changes:
                break
        return masks
