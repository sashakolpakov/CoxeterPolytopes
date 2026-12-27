"""Every retaining node is missed by a second minimal empty intersection."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations,combinations
from . import compact_endpoint_reach as core,compact_angular_groups as gr
from . import compact_angular_extension as ex,compact_angular_incidence as mark,compact_angular_model as am
from .compact_distances import O,Z,root,Row
from .compact_angular_model import join
DESCRIPTION="research/global_formulation/compact_angular_intersection.md"


@lru_cache(None)
def branches(a):
    """Keep the order of the side nodes, quotient the order of the retaining nodes."""
    out=defaultdict(set)
    m=a+1
    for k,A in gr.catalog():
        if k!=a or len(A)==m:
            continue
        for pi in permutations(range(m)):
            B=min(core.sub(A,pi+p) for p in permutations(range(m,len(A))))
            out[core.sub(B,range(m))].add(B)
    return {B:tuple(sorted(V)) for B,V in out.items()}


def candidates(A,a,r,n):
    S=tuple(range(a+1))
    assert r not in S
    other=tuple(j for j in range(a+1,len(A)) if j!=r)
    D=core.sub(A,S)
    found=set()
    for B in branches(a)[D]:
        J=tuple(range(a+1,len(B)))
        # The second obstruction cannot be contained in the first one.
        for shared in range(min(len(other),len(J)-1)+1):
            if len(A)+len(J)-shared>n+1:
                continue
            for R in permutations(other,shared):
                for K in combinations(J,shared):
                    if core.sub(A,S+R)!=core.sub(B,S+K):
                        continue
                    G=ex.glue(B,A,S+R,S+K)
                    if G not in found and all(ex.spherical(core.omit(G,s)) for s in S):
                        found.add(G)
                        yield G


@lru_cache(None)
def families(n):
    return tuple({r:tuple(candidates(A,a,r,n)) for r in range(a+1,len(A))}
                 for a,A in gr.catalog())


@lru_cache(None)
def metrics(A,h,i):
    return ex.metric(core.sub(A,(h,i)+tuple(j for j in range(len(A)) if j not in (h,i))))


def lower(A,h,i,fam):
    values=[metrics(A,h,i)]
    for G in fam.values():
        if not G:
            return None
        values.append(tuple(map(min,zip(*(metrics(D,h,i) for D in G),strict=True))))
    return tuple(map(max,zip(*values,strict=True)))


@lru_cache(None)
def edge_table(n):
    return {(g,h,i):lower(A,h,i,families(n)[g]) for g,(a,A) in enumerate(gr.catalog())
            for h in range(a+1) for i in range(a+1) if h!=i}


def grounded(A,h,i):
    nodes,=[J for J in ex.cparts(A,(h,)) if i in J]
    J=(i,)
    while len(J)<len(nodes):
        J+=(min(j for j in nodes if j not in J and any(A[j][t]!=2 for t in J)),)
    return core.sub(A,J)


@lru_cache(None)
def roots(n,B):
    return frozenset((T,i) for T,d in ex.representatives(n).items() if T[1]>=len(B)
          for i in sorted(set(d.values())) if any(ex.embeddings(mark.labels(T,t),B,i)
          for t in ex.versions(T)))


@lru_cache(None)
def permitted(n):
    choices={}
    for k,entries in ex.template_list().items():
        options=set(ex.occupations(n)[k])
        for g,h,i in entries:
            # Equivalent markings produce exactly the same necessary tests.
            for U in families(n)[g].values():
                options.intersection_update(set().union(*(roots(n,grounded(A,h,i)) for A in U)))
        choices[k]=frozenset(options)
    return choices


def report(n):
    weights=families(n)
    allowed=permitted(n)
    table=edge_table(n)
    groups={}
    for g,(a,A) in enumerate(gr.catalog()):
        changed=Counter()
        m=0
        for h in range(a+1):
            for i in range(a+1):
                if h==i:
                    continue
                k=ex.rooted_key(a,A,h,i)
                if not allowed[k]:
                    changed["impossible"]+=1
                else:
                    c=table[g,h,i]
                    assert c
                    old=metrics(A,h,i)
                    if c[0]>old[0]:
                        changed["stronger"]+=1
                    m+=len(allowed[k])
        groups[str(g)]=dict(size=a,core=A,partners={str(r):len(v) for r,v in weights[g].items()},
            eligible=m,changes=dict(changed),vanishes=bool(changed["impossible"]))
    return dict(dimension=n,carrier_pairs=sum(map(len,allowed.values())),
       possible_groups=dict(Counter(x["size"] for x in groups.values() if not x["vanishes"])),
       forced_zero=dict(Counter(x["size"] for x in groups.values() if x["vanishes"])),
       improved=sum(v and v[0]>metrics(gr.catalog()[g][1],h,i)[0] or False
                    for (g,h,i),v in table.items()),details=groups)


def measurement(sample,fixture):
    F=sample[0]
    n=8
    allowed=permitted(n)
    table=edge_table(n)
    tests=0
    for k,old,h,x,y in ex.measurement(sample,fixture):
        assert old in allowed[k],(k,old)
        for g,u,v in ex.template_list()[k]:
            l=table[g,u,v][0]
            assert (x+y-h*(l-1)).sign()>=0
        tests+=1
    assert tests==328
    return tests
