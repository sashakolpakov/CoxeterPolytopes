"""Native first and second moments of the common two-face supporting forest.

A finite vertex of rank R deletes an unordered node pair. A cusp of total
affine rank R deletes a pair in one distinguished factor and one node from
every other factor. The cusp population already includes V=product(r+1);
the deleted pair and every spectator single sum are divided by the factor
order. The rate for an unspecified distinguished factor of rank r is r/2.

For an additive white statistic the square has a term from each native
occurrence and another from each ordered pair of distinct occurrences,
including equal types. This uses only first and factorial-second moments.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod

from . import marked_wall_partners as partners, shared_mixed_edges as mixed, supporting_counts

SOURCE = "research/global_formulation/common_face_component_moments.py"
SOURCES = tuple(sorted(set((*partners.SOURCES,SOURCE))))
N = mixed.N


def labels():
    return tuple(t for t in mixed._types(False) if t[1]<=N-2)


def _profile(g,deleted):
    unseen = set(range(len(g)))-set(deleted)
    out = []
    while unseen:
        node = unseen.pop()
        todo,nodes = [node],{node}
        while todo:
            more = unseen.intersection(g[todo.pop()])
            nodes.update(more)
            unseen.difference_update(more)
            todo.extend(more)
        family = supporting_counts.family(g,nodes)
        out.append((family[0],len(nodes)))
    return tuple(sorted(out))


@cache
def _single(t,ideal):
    g = supporting_counts.labelled_graph(*t,ideal)
    return tuple(Counter(_profile(g,(i,)) for i in range(len(g))).items())


@cache
def _double(t,ideal):
    # The second deletion belongs to one spherical component of the first
    # deletion. Every unordered native pair occurs in both deletion orders.
    twice = Counter()
    for forest,freq in _single(t,ideal):
        for j,v in enumerate(forest):
            rest = forest[:j]+forest[j+1:]
            for new,count in _single(v,False):
                twice[tuple(sorted(rest+new))] += freq*count
    order = t[1]+int(ideal)
    if sum(twice.values())!=order*(order-1) or any(n%2 for n in twice.values()):
        raise ValueError("The two orders of native deletion did not pair")
    return tuple((v,n//2) for v,n in twice.items())


def _native(t,ideal,b):
    def moments(profiles):
        first = square = 0
        for forest,n in profiles:
            v = sum(b.get(k,0) for k in forest)
            first += n*v
            square += n*v*v
        return first,square
    a = 0 if ideal else b.get(t,0)
    u,U = moments(_single(t,ideal))
    v,V = moments(_double(t,ideal))
    return (a,u,v),(a*a,U,V)


def _own(rank,t,ideal,stats):
    a,s,d = stats
    outside = rank-t[1]
    if ideal:
        return F(2*d+outside*s,2*(t[1]+1))
    return d+outside*s+comb(outside,2)*a


def _cross(rank,t,v,ideal,first,second):
    a,u,b = first
    c,w,d = second
    outside = rank-t[1]-v[1]
    if ideal:
        return F(2*b*w+2*u*d+outside*u*w,2*(t[1]+1)*(v[1]+1))
    return b*c+a*d+u*w+outside*(u*c+a*w)+comb(outside,2)*a*c


def _layout(parent,side):
    if side not in ("finite","ideal"):
        raise ValueError("Unknown endpoint population")
    f,i,sf,si = mixed._populations(parent)
    pop,unit,rank,measure = (i,si/N,N-1,mixed.IDEAL) if side=="ideal" else (f,sf/N**3,N,mixed.FINITE)
    seconds = {tuple(sorted(m)):s for m,s in parent["metadata"]["moment_coordinates"][measure]
               if len(m)==2 and all(k.startswith("u_") for k in m)}
    return pop,unit,rank,seconds


def _pairs(side,pop,rank,seconds):
    for t,v in combinations_with_replacement(sorted(pop),2):
        if t[1]+v[1]<=rank:
            represented = seconds.get(partners._moment_key(t,v))
            yield t,v,represented or partners._pair_name(side,t,v),represented is not None


def _forms(side,pop,unit,rank,seconds,b):
    mass,first,square = {},{},{}
    ideal = side=="ideal"
    stat = {}
    for t,name in pop.items():
        stat[t],squared = _native(t,ideal,b)
        partners._add(mass,name,unit*t[1]*F(1 if ideal else rank-1,2))
        partners._add(first,name,unit*_own(rank,t,ideal,stat[t]))
        partners._add(square,name,unit*_own(rank,t,ideal,squared))
    for t,v,name,raw in _pairs(side,pop,rank,seconds):
        coeff = (1 if t==v else 2)*_cross(rank,t,v,ideal,stat[t],stat[v])
        if coeff:
            partners._add(square,name,unit*N*coeff if raw else coeff)
            if raw and t==v:
                partners._add(square,pop[t],-unit*coeff)
    return mass,first,square


def corner_forms(parent,side,b):
    """Original coordinates for the sums of 1, z and z² over all corners."""
    if not set(b)<=set(labels()) or any(type(v) is not int for v in b.values()):
        raise ValueError("Use integral coefficients on the complete rank-55 spherical schema")
    return _forms(side,*_layout(parent,side),b)


def corner_matrix(parent,side,point,labels=None):
    """Return spherical labels and a floating augmented Gram for pricing only."""
    import numpy as np
    schema = tuple(t for t in mixed._types(False) if t[1]<=N-2)
    ordered = tuple(labels) if labels is not None else schema
    if len(set(ordered))!=len(ordered) or not set(ordered)<=set(schema):
        raise ValueError("Invalid spherical pricing coordinates")
    positions = {t:i for i,t in enumerate(ordered)}
    size = len(ordered)
    pop,unit,rank,seconds = _layout(parent,side)
    ideal = side=="ideal"
    weights = {t:F(point[n])*unit for t,n in pop.items()}
    pairs = []
    active = {t for t,q in weights.items() if q}
    for t,v,n,raw in _pairs(side,pop,rank,seconds):
        q = F(point[n])
        if raw:
            q = q*unit*N-(weights[t] if t==v else 0)
        if q:
            active.update((t,v))
            pairs.append((t,v,float(q)))
    moment = np.zeros((size+1,size+1))
    means = {}
    for t in sorted(active):
        a = np.zeros(size)
        if not ideal and t in positions:
            a[positions[t]] = 1
        def hist(profiles):
            first = np.zeros(size)
            sq = np.zeros((size,size))
            for forest,freq in profiles:
                idx = [positions[k] for k in forest if k in positions]
                for j in idx:
                    first[j] += freq
                    for k in idx:
                        sq[j,k] += freq
            return first,sq
        u,U = hist(_single(t,ideal))
        d,D = hist(_double(t,ideal))
        means[t] = a,u,d
        w = float(weights[t])
        moment[0,0] += w*t[1]*(1 if ideal else rank-1)/2
        outside = rank-t[1]
        if ideal:
            moment[0,1:] += (w/(t[1]+1))*(d+outside*u/2)
            moment[1:,1:] += (w/(t[1]+1))*(D+outside*U/2)
        else:
            moment[0,1:] += w*(d+outside*u+comb(outside,2)*a)
            moment[1:,1:] += w*(D+outside*U+comb(outside,2)*np.outer(a,a))
    for t,v,w in pairs:
        a,u,b = means[t]
        c,s,d = means[v]
        outside = rank-t[1]-v[1]
        if ideal:
            block = (np.outer(b,s)+np.outer(u,d)+(outside/2)*np.outer(u,s))/((t[1]+1)*(v[1]+1))
        else:
            block = np.outer(b,c)+np.outer(a,d)+np.outer(u,s)
            block += outside*(np.outer(u,c)+np.outer(a,s))+comb(outside,2)*np.outer(a,c)
        moment[1:,1:] += (w*(0.5 if t==v else 1.0))*(block+block.T)
    moment[1:,0] = moment[0,1:]
    return ordered,moment


def local_checks():
    """Compare original LP forms against a literal census, including repeated factors."""
    results = {}
    for side,forest in (("finite",(("H",3),("A",3),("A",3))),
                        ("ideal",(("G",2),("C",2),("C",2)))):
        ideal = side=="ideal"
        rank = sum(t[1] for t in forest)
        weight = prod(t[1]+1 for t in forest) if ideal else 1
        unit = F(3,7)
        pop = {t:str(t) for t in set(forest)}
        multiplicity = Counter(forest)
        point = {v:F(weight*multiplicity[t])/unit for t,v in pop.items()}
        diag = forest[1]
        seconds = {partners._moment_key(diag,diag):"raw repeated diagonal",
                   partners._moment_key(forest[0],forest[0]):"raw singleton diagonal"}
        for t,v,n,raw in _pairs(side,pop,rank,seconds):
            ordered = weight*multiplicity[t]*(multiplicity[v]-int(t==v))
            point[n] = F(ordered+(weight*multiplicity[t] if t==v else 0))/(unit*N) if raw else F(ordered)
        graphs = [supporting_counts.labelled_graph(*t,ideal) for t in forest]
        nodes = [(i,j) for i,g in enumerate(graphs) for j in range(len(g))]
        if not ideal:
            corners = [tuple(tuple(j for k,j in pair if k==i) for i in range(len(forest)))
                       for pair in combinations(nodes,2)]
        else:
            corners = [deleted for h in range(len(graphs)) for deleted in product(*(
                combinations(range(len(g)),2 if i==h else 1) for i,g in enumerate(graphs)))]
        profiles = [sum((_profile(g,d) for g,d in zip(graphs,pick,strict=True)),()) for pick in corners]
        if any(sum(t[1] for t in w)!=rank-(1 if ideal else 2) for w in profiles):
            raise ValueError("Wrong supporting rank in the literal corner census")
        statistics = ({("A",1):2,("B",2):-3,("I",2):4,("A",3):-1},
                      {t:t[1] for white in profiles for t in white})
        for b in statistics:
            literal = [sum(b.get(t,0) for t in white) for white in profiles]
            expected = len(literal),sum(literal),sum(z*z for z in literal)
            forms = _forms(side,pop,unit,rank,seconds,b)
            got = tuple(sum((c*point[n] for n,c in row.items()),F(0)) for row in forms)
            if got!=expected:
                raise ValueError("Original first/factorial-second forms differ from a literal corner census")
        results[side] = dict(corners=len(corners),mixed_signed_and_rank_statistics=True,
                             repeated_native_occurrence=True,raw_and_factorial_coordinates=True)
    return results
