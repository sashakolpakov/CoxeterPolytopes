"""Rooted incidence tests on all marked minimal intersections."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,permutations
from . import compact_angular_groups as group,compact_angular_model as am,compact_endpoint_reach as core
from . import compact_angular_perspective as side,data,conic
from .compact_distances import Row,O,Z
from .compact_angular_model import join
DESCRIPTION="research/global_formulation/compact_angular_incidence.md"


def labels(T,label=5):
    g=data.graph(*T)
    def value(i,j):
        k=max(i,j)
        if i==j:
            return 1
        if j not in g[i]:
            return 2
        if T[0]=="I":
            return label
        if T[0]=="H" and k==1:
            return 5
        if (T[0]=="B" and k==T[1]-1) or (T[0]=="F" and k==2):
            return 4
        return 3
    return tuple(tuple(value(i,j) for i in range(T[1])) for j in range(T[1]))


def mark_key(A,S,J):
    pairs=tuple(combinations(range(len(S)),2))
    def canon(t):
        return min("".join(str(A[v[i]][v[j]]) for i,j in pairs)
                   for a in permutations(t) for b in permutations(set(S)-set(t)) for v in (a+b,))
    return str(len(S))+"r"+canon(J),str(len(S))+"u"+canon(())


@lru_cache(None)
def patterns(A,J):
    wanted=set(J)
    marks=set()
    for k in range(len(J),min(len(A),4)+1):
        for S in combinations(range(len(A)),k):
            if not wanted<=set(S):
                continue
            Q0=set([J[0]])
            while True:
                start=len(Q0)
                Q0.update(i for i in S if any(A[i][j]>2 for j in tuple(Q0)))
                if len(Q0)==start:
                    break
            if len(Q0)!=k:
                continue
            marks.update(mark_key(A,S,J))
            edges={A[i][j] for i,j in combinations(S,2) if A[i][j]>2}
            for e in edges:
                marks.add("label"+str(e))
                marks.add("size"+str(k)+"label"+str(e))
            if any(e>=5 for e in edges):
                marks.add("five")
                marks.add("size"+str(k)+"five")
    return frozenset(marks)


@lru_cache(None)
def allowed(T,J):
    return frozenset().union(*(patterns(labels(T,j),J) for j in ((5,6,7) if T==am.BIG else (5,))))


@lru_cache(None)
def mandatory(A,h,J):
    return patterns(core.omit(A,h),tuple(i-int(i>h) for i in J))


class Counters:
    def __init__(self):
        self.data=defaultdict(list)

    def charge(self,marks,terms):
        for pat in marks:
            for t,v in terms:
                if v:
                    self.data[t,pat].append(v)

    def totals(self):
        return {key:group.sumrow(v) for key,v in self.data.items()}


def node(X,z,y):
    return (("node_edge",z),("node_axis",X),("node_heavy",y),("node_other",z-y))


def pair(m,z,x):
    return (("corner_vertex",m),("corner_face",z),("corner_release",m-z),
            ("corner_axes",x),("corner_sides",2*(m-z)-x))


def budget(p):
    obs=Counters()
    for (c,T),(m,e) in p.pop.items():
        I=range(T[1])
        v={i:p.V[join("axis",c,T,i)] for i in I}
        for i in I:
            obs.charge(allowed(T,(i,)),node(v[i],m-v[i],p.V[join("heavy_exchange",c,T,i)]))
        for i,j in combinations(I,2):
            z=p.V[join("projection","in",c,T,i,j)]
            obs.charge(allowed(T,(i,j)),pair(m,z,v[i]+v[j]))
    return obs.totals()


def demands(p):
    obs=Counters()
    for g,(a,A) in enumerate(group.catalog()):
        S=tuple(range(a+1))
        weights={frozenset(B):p.V[group.weight_key(g,B)]
                 for B in group.walks.subsets(S) if len(B)<=a}
        @lru_cache(None)
        def available(J):
            return group.sumrow(v for B,v in weights.items() if B.isdisjoint(J))
        def value(*items):
            return available(tuple(sorted(items)))
        for h in S:
            T=tuple(i for i in S if i!=h)
            H=value(h)
            for i in T:
                z=value(h,i)
                obs.charge(mandatory(A,h,(i,)),node(H-z,z,z if group.heavy(A[h][i]) else Row()))
            for i,j in combinations(T,2):
                obs.charge(mandatory(A,h,(i,j)),pair(H,value(h,i,j),2*H-value(h,i)-value(h,j)))
    return obs.totals()


def compare(p):
    assert not p.light
    B=budget(p)
    W=demands(p)
    out={}
    for key,v in sorted(W.items()):
        tag=join("pattern",*key)
        out[tag]=B.get(key,Row())-v
    return out

def add(p):
    for k,v in compare(p).items():
        p.ge(k,v)


def example(fixture):
    p,F,basic,total,test=side.measurements(fixture)
    cuts=compare(p)
    pos=0
    for k,v in cuts.items():
        val=am.element_value(v,basic,F)
        assert val.sign()>=0,(k,val.encoded())
        pos+=val.sign()>0
    for k,v in cuts.items():
        p.ge(k,v)
    test["extended8"]=side.default_check(p,F,basic,total)
    return dict(control=test,computed_rows=len(cuts),positive=pos)


class View:
    """Exactly the old observed coordinate names, without constructing a new model."""
    def __init__(self,P):
        self.n=n=P["metadata"]["threshold"]
        self.light=P["metadata"]["simply_laced_meeting_pairs"]
        assert n in (9,10) and not self.light
        self.V={s:Row({s:O}) for s in P["variables"]}
        self.pop={(c,T):(self.V[join("copies",c,T)],self.V[join("energy",c,T)])
            for c,U in am.scope(n,False).items() for T in U}
