"""Adaptive refinement of unresolved local distance intervals. No solver."""
from dataclasses import replace
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from compact_wall import I,O,Z,S,H,lo,hi,up,low,nnroot,Range,angle
from compact_wall_pairs import State
from compact_polygon import Polygon


class Refine:
    def __init__(self,D,steps=72,depth=40,labels=32,old_sets=1):
        self.D,self.steps,self.depth,self.labels,self.old_sets = D,steps,depth,labels,old_sets
        self.polygon = Polygon(D)
        self.trials = self.done = self.conflict = self.deepest = 0

    @lru_cache(8192)
    def state(self,r):
        w = self.D.make(r)
        if w is None:
            return None
        w.rows = self.D.all_rows(w)
        return State(self.D,w,[])

    def children(self,r):
        k = r.kind
        sig = k.retained+(((k.i,k.label),) if k.label else ())
        tail = [(m,j) for j,m in sig if -self.labels<=m<=-7]
        if not tail:
            if k.label==-1 and r.z0<r.z1:
                return r.split()
            return ()
        m,j = max(tail)
        result = []
        for a in (-m,m-1):
            E = tuple((b,a if b==j else l) for b,l in k.retained)
            t = replace(k,label=a if j==k.i else k.label,retained=E)
            v = self.D.retained(t.i,t.retained)[0]
            if t.label==-1:
                end = min(r.z1,1/(1+v.l))
                if end>=r.z0:
                    result.append(Range(t,r.z0,end,r.foreign))
            else:
                b = 1/(v+angle(t.label))
                if b.u>=r.z0 and r.z1>=b.l:
                    result.append(Range(t,max(r.z0,b.l),min(r.z1,b.u),r.foreign))
        return tuple(result)

    @lru_cache(24576)
    def projected(self,w,mask):
        if not mask:
            return w.native,w.charge,()
        C = self.D.inverse(mask)
        g = tuple(sum((c*C[i][j] for i,c in w.beta if mask&(1<<i)),I(0)) for j in self.D.old)
        A = tuple(u-t for u,t in zip(w.native,g))
        B = w.charge-sum((c*g[i] for i,c in w.beta),I(0))
        return A,B,g

    def extra(self,a,b,A,B,s,t,u,v,g):
        # Gram of projected normals [[u,-g],[-g,v]].
        # Every displayed displacement is in the original chamber.
        R = self.D.row
        d = u*v-g**2
        if d.l>=0 and u.l>0 and v.l>0:
            l,r = v*s+g*t,u*t+g*s
            L = l.l*s.l+r.l*t.l
            if L<=0:
                return
            z = L/(1+hi(d.u/(d.u+L)))
            yield R(tuple(l*h+r*k for h,k in zip(A,B)),z)
        elif d.u<=0:
            if u.l>0:
                right = g.l*s.l+u.l*t.l-hi(-u.u*d.l)
                if right>0:
                    yield R(tuple(g*h+u*k for h,k in zip(A,B)),right)
            if v.l>0:
                right = v.l*s.l+g.l*t.l-hi(-v.u*d.l)
                if right>0:
                    yield R(tuple(v*h+g*k for h,k in zip(A,B)),right)

    @lru_cache(32768)
    def joint(self,u,v):
        if self.overlap(u,v):
            return ()
        if not u.match(v):
            return None
        i,j = u.i,v.i
        D = self.D
        t,norm = self.polygon.metrics(u,v)
        if t<0:
            return None
        if not t:
            return ()
        rows = [(D.pair_line(min(i,j),max(i,j))[0],t)]
        if getattr(D,'chords',False):
            from compact_wall_pairs import chord,link_prices
            left = low(max(u.wall.low[i],v.wall.low[i]))
            right = low(max(u.wall.low[j],v.wall.low[j]))
            norm = max(norm,link_prices(self.polygon.terms(u,j)[1],u.required[j]),
                       link_prices(self.polygon.terms(v,i)[1],v.required[i]))
            cut = chord(D,i,j,norm,left,right)
            if cut is not None:
                rows.append(cut)
        if self.old_sets==0:
            return tuple(rows)
        r,w = u.wall,v.wall
        l,h = u.gap(v)
        L,H = self.polygon.interval(u,v)
        z = I(r.cell.z0,r.cell.z1)*I(w.cell.z0,w.cell.z1)
        a = max(Q(l,S**2),z.l*Q(L,S),Z)
        b = Q(h,S**2)
        if H is not None:
            b = min(b,z.u*Q(H,S))
        if b<a:
            return None
        gap = I(a,b)
        masks = {0,D.chain[i]&D.chain[j]}
        if self.old_sets>=2:
            scope = 0
            for k,c in (*r.beta,*w.beta):
                scope |= 1<<k
            for k in range(D.r):
                if (1<<k)&scope:
                    masks.add(1<<k)
            masks.add(D.all^scope)
            for q in r.cell.kind.bad+w.cell.kind.bad:
                masks.add(q)
        for M in masks:
            A,x,G = self.projected(r,M)
            B,y,J = self.projected(w,M)
            K = gap
            if M:
                K += sum((c*G[k] for k,c in w.beta),I(0))
            rows.extend(self.extra(i,j,A,B,r.height,w.height,x,y,K))
        return tuple(rows)

    @staticmethod
    def overlap(u,v):
        if not (u.allowed&(1<<v.i) and v.allowed&(1<<u.i)):
            return False
        if u.P>v.Q or v.P>u.Q or len(u.sig)!=len(v.sig):
            return False
        for (i,k),(j,l) in zip(u.sig,v.sig):
            if i!=j:
                return False
            if k==l or k<=-7 and (l<=-7 or l>=-k) or l<=-7 and k>=-l:
                continue
            return False
        return True

    def eliminate(self,cells,level=0):
        self.trials += 1
        self.D.emit('refine',self.trials,self.conflict,self.done,self.deepest)
        self.deepest = max(self.deepest,level)
        W = [self.state(r) for r in cells]
        if not all(W):
            self.conflict += 1
            return True
        rows = []
        for a in W:
            rows.extend(a.wall.rows)
        for a,b in combinations(W,2):
            terms = self.joint(a,b)
            if terms is None:
                self.conflict += 1
                return True
            rows.extend(terms)
        D = self.D
        bound = D.estimate(rows,self.steps,D.E)
        if bound>=D.E:
            self.done += 1
            return True
        choices = []
        for i,r in enumerate(cells):
            alternatives = self.children(r)
            if alternatives:
                m = max((a for k,a in W[i].sig if a<=-7),default=0)
                size = 2 if m else r.z1-r.z0
                choices.append((size,m,-i,alternatives))
        if choices and level<self.depth:
            _,_,k,children = max(choices)
            j = -k
            for child in children:
                if not self.eliminate(cells[:j]+(child,)+cells[j+1:],level+1):
                    return False
            return True
        bound = D.estimate(rows,max(self.steps,800),D.E)
        if bound>=D.E:
            self.done += 1
            return True
        print('unresolved at depth',level,'price',float(bound),
              [(a.i,a.sig,round(a.z/S,8),round(a.Z/S,8)) for a in W],flush=True)
        return False

    def proof(self,u):
        chosen = []
        used = 0
        for a in u:
            # A forced common opposite can be represented by either copy.
            if a.forced&used:
                continue
            used |= a.forced
            chosen.append(a.wall.cell)
        return self.eliminate(tuple(chosen))
