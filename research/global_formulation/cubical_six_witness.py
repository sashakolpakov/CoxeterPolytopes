"""Search for an explicit six-cube sign graph passing the vertex-shape relaxation.

A base partition assigns exactly one chosen crossing to every axis pair,
with the two marked neighbors of an axis assigned its small sign (1).
The base graph may be the entire graph. Further crossings can repeat the
large sign's original partner on the small sign, on at most one additional
partner per axis. The two original sign choices for a pair can therefore
be extended by flipping a large sign to small at either or both ends.
Every candidate is checked at all 64 vertices. Finite and ideal shapes
use the same local spherical/affine visibility test as the seven-axis
census. Successful assignments certify only this combinatorial test.
The optional completion search has an explicit node and seed limit.
"""
from functools import cache
from itertools import combinations

from . import cubical_axis_partitions as axes

BANK="cubical_six_witness"
SOURCES=tuple(sorted({*axes.SOURCES,"research/global_formulation/cubical_six_witness.py"}))
N=6
PAIRS=tuple(combinations(range(N),2))


def _bases():
    options=axes._splits(N)
    cycles=axes._cycles(N)
    valid=[[(1<<len(cycles))-1 for _ in o] for o in options]
    ending=[0]*N
    for idx,cycle in enumerate(cycles):
        if len(cycle)==N:
            continue
        bit=1<<idx
        ending[max(cycle)]|=bit
        for t,i in enumerate(cycle):
            x,y=1<<cycle[t-1],1<<cycle[(t+1)%len(cycle)]
            for j,s in enumerate(options[i]):
                if bool(s&x)!=bool(s&y):
                    valid[i][j]^=bit
    def visit(parts,live):
        i=len(parts)
        if i==N:
            yield parts
            return
        for j,s in enumerate(options[i] if i else options[i][:1]):
            mask=live & valid[i][j]
            if not mask & ending[i]:
                yield from visit((*parts,s),mask)
    yield from visit((),(1<<len(cycles))-1)


def _original(parts):
    return tuple(2*int(bool(parts[i] & 1<<j))+int(bool(parts[j] & 1<<i)) for i,j in PAIRS)


@cache
def _vertices(edge,signpair):
    i,j=PAIRS[edge]
    return tuple(x for x in range(1<<N) if 2*((x>>i)&1)+((x>>j)&1)==signpair)


def _words(crossings):
    result=[0]*(1<<N)
    for edge,mask in enumerate(crossings):
        for sig in range(4):
            if mask & 1<<sig:
                for vertex in _vertices(edge,sig):
                    result[vertex]|=1<<edge
    return result


@cache
def _local(word):
    graph=[set() for _ in range(N)]
    for bit,(i,j) in enumerate(PAIRS):
        if word & 1<<bit:
            graph[i].add(j)
            graph[j].add(i)
    return axes._vertex_options(graph)


def _summary(words,compact):
    failures=[]
    for vertex,word in enumerate(words):
        finite,cusp=_local(word)
        if not (finite or (cusp and not compact)):
            failures.append(vertex)
    return failures


def _certificate(parts,masks):
    native=tuple(1<<x for x in _original(parts))
    partners=[(set(),set()) for _ in range(N)]
    edges=[]
    for k,((i,j),mask) in enumerate(zip(PAIRS,masks)):
        if not mask & native[k] or not 1<=mask<16:
            raise ValueError("Uncovered required crossing")
        for t in range(4):
            if mask & 1<<t:
                a,b=divmod(t,2)
                edges.append([i,a,j,b])
                partners[i][a].add(j)
                partners[j][b].add(i)
    if any(len(s)>3 for pair in partners for s in pair):
        raise ValueError("A signed facet serves more than three axes")
    marks=[]
    for vertex,word in enumerate(_words(masks)):
        finite,cusp=_local(word)
        graph=[set() for _ in range(N)]
        for i,a,j,b in edges:
            if ((vertex>>i)&1)==a and ((vertex>>j)&1)==b:
                graph[i].add(j)
                graph[j].add(i)
        if (finite,cusp)!=axes._vertex_options(graph) or not (finite or cusp):
            raise ValueError("Explicit signed wall replay failed")
        marks.append("finite" if finite else "affine")
    return dict(small_side_axis_masks=list(parts),acute_crossings=edges,
                vertex_labels_in_binary_axis_order=marks,finite_count=marks.count("finite"),
                needs_ideal_count=marks.count("affine"),tested_vertices=64,
                extra_crossings=len(edges)-len(PAIRS),geometric_realization_claimed=False)


def _try_seed(parts,compact,node_limit):
    original=_original(parts)
    base=tuple(1<<s for s in original)
    visited=set()
    def visit(masks,words,extra_partner):
        if masks in visited or len(visited)>=node_limit:
            return None
        visited.add(masks)
        failures=_summary(words,compact)
        if not failures:
            return _certificate(parts,masks)
        # Any repair must add at least one of the missing edges visible at
        # this failing vertex. Adding one never removes another crossing.
        x=failures[0]
        for k,(i,j) in enumerate(PAIRS):
            a,b=(x>>i)&1,(x>>j)&1
            sig=2*a+b
            if masks[k] & 1<<sig:
                continue
            oi,oj=divmod(original[k],2)
            if a<oi or b<oj:
                continue
            if ((a>oi and extra_partner[i] not in (-1,j)) or
                    (b>oj and extra_partner[j] not in (-1,i))):
                continue
            nxt=list(extra_partner)
            if a>oi:
                nxt[i]=j
            if b>oj:
                nxt[j]=i
            updated=list(words)
            for vertex in _vertices(k,sig):
                updated[vertex]|=1<<k
            new=(*masks[:k],masks[k]|1<<sig,*masks[k+1:])
            cert=visit(new,updated,nxt)
            if cert is not None:
                return cert
        return None
    cert=visit(base,_words(base),[-1]*N)
    return cert,len(visited)


def search(completion_nodes=12000,completion_seeds=64):
    if completion_nodes<0 or completion_seeds<0:
        raise ValueError("Completion budgets must be nonnegative")
    ball=[]
    found=None
    compact=None
    screened=0
    for parts in _bases():
        screened+=1
        base=tuple(1<<x for x in _original(parts))
        words=_words(base)
        finite_fail=_summary(words,True)
        any_fail=_summary(words,False)
        if not any_fail and found is None:
            found=_certificate(parts,base)
        if not finite_fail:
            compact=_certificate(parts,base)
            break
        ball.append((len(any_fail),len(finite_fail),parts))
    bounded=[]
    spent=0
    for target in (False,True):
        if compact is not None or (not target and found is not None):
            continue
        limit=completion_nodes-spent if target else completion_nodes//2
        seeds=sorted(ball,key=lambda p:(p[int(target)],p[1-int(target)],p[2]))[:completion_seeds]
        used=0
        tried=0
        for _,_,parts in seeds:
            if used>=limit:
                break
            cert,count=_try_seed(parts,target,min(256,limit-used))
            used+=count
            tried+=1
            if cert is not None:
                if found is None:
                    found=cert
                if cert["finite_count"]==64:
                    compact=cert
                break
        bounded.append(dict(target="compact" if target else "finite_or_ideal",seeds=tried,nodes=used))
        spent+=used
    return dict(base_partitions_screened=screened,all_base_survivors_checked=screened==10452,
                all_vertex_witness=found,compact_witness=compact,optional_search=bounded,
                dimension_six_exclusion_claimed=False,geometric_realization_claimed=False)


def local_checks():
    return search()
