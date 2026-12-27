"""Count pairs of mixed edge directions at the same polytope vertex.

Normalize every count by f2. At a finite vertex the n edge directions form
a clique of corners. Pairs within a connected spherical component are the
nonright corners, and pairs from different components are the right corners,
by strict inverse-Gram positivity in each irreducible block. At a cusp the
directions form the vertices of the product of simplices in its link.
Every corner lies on a unique simplex line: one varying factor of rank r
and all spectator coordinates fixed. The line has r+1 directions. Each
factor occurrence supplies V/(r+1) such lines when its link has V vertices.
Color a direction mixed exactly when the other edge endpoint has opposite
status. Every mixed physical edge has one end of each status.

For a clique of size h with d mixed directions the numbers of pairs,
mixed incidences and doubly mixed pairs are binom(h,2), (h-1)d and
binom(d,2). For every integer k, binom(d,2) >= k*d-binom(k+1,2).
For any pair of direction labels the count with both mixed is bounded
by each single-label frequency. In a pooled deletion role with c labels,
average the valid oriented bounds under permutations of those c labels.
Ordering the roles by their mean single-label frequencies gives the sum
of pairwise minima. This upper estimate allows arbitrary correlations and
does not require any geometric automorphism to interchange pooled labels.

For each finite type t of rank r orient the cross-component pairs that start
in a tagged t occurrence. There are K=r(n-r) such pairs per occurrence.
Their mixed-first count A is (n-r) times the native mixed count. Their
mixed-second count B is r times the number of t occurrences counted as
spectators on physical mixed edges. The mixed-both count lies between
max(0,A+B-K) and min(A,B). Summing every type and dividing by two counts
right corners exactly once, also for distinct occurrences of the same type.
At rank n these cross counts vanish.

For each corner class let C be its pair count, M its mixed incidences, and
P its count with both directions mixed. Its counts with zero, one and two
mixed directions are C-M+P, M-2P, P. Around each triangle or quadrilateral
the binary cyclic status fixes the slots having degrees in a given set J.
At least max(0, class count - slots outside J) of its class must occupy J.
For every longer polygon the full color pool obeys max(0,M-C)<=P<=M/2;
minimize its J count on this interval and subtract its unselected corners.
Every actual polytope satisfies all these inequalities simultaneously and
P_whole=P_internal+P_right. Pricing chooses only valid affine terms from
the maxima and minima at an exact parent point and eliminates the P's.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

from . import conic, mixed_edge_forest_transport as tr, polygon_vertex_status as status
from . import shared_mixed_edges as mixed
from .cusp_height_pricing import _checked_point
from .moments import Program


BANK = "colored_link_pairs"
N = tr.N
GROUPS = ("whole", "internal", "right", "ideal")
SETS = tuple(sub for size in (1,2) for sub in combinations(range(3),size))
SOURCES = tuple(sorted(set((*tr.SOURCES,*status.SOURCES,
    "research/global_formulation/colored_link_pairs.py",
    "research/global_formulation/cusp_height_pricing.py",
    "research/global_formulation/mixed_edge_forest_transport.py",
    "research/global_formulation/polygon_vertex_status.py"))))


def _minus(a,b):
    return conic.plus(a,conic.times(-1,b))


def _choose(rows,point,upper=False):
    return (min if upper else max)(rows,key=lambda form:conic.value(form,point))


def _clique(h,line,roles,point):
    """C, M and globally valid priced lower/upper bounds for P on these lines."""
    if sum(c for _,c in roles)!=h:
        raise ValueError("Incomplete set of directions in a clique")
    single = {name:F(1) for name,_ in roles}
    S,L = conic.value(single,point),conic.value(line,point)
    if L<0 or not 0<=S<=h*L:
        raise ValueError("Clique mixed mass is outside its role supply")
    k = min(h-1,int(S//L)) if L else 0
    lo = _minus(conic.times(k,single),conic.times(comb(k+1,2),line))
    hi = {}
    previous = 0
    for name,count in sorted(roles,key=lambda v:(point[v[0]]/v[1],v[0])):
        coefficient = h-previous-F(count+1,2)
        if coefficient:
            hi[name] = coefficient
        previous += count
    return (conic.times(comb(h,2),line),conic.times(h-1,single),lo,hi)


@cache
def _roles(key,affine):
    return tuple((tr._name(affine,key,i),copies) for i,(_,copies) in
                 enumerate(tr._profiles(key,affine)))


def _overlap(K,A,B,point):
    return (_choose([{},_minus(conic.plus(A,B),K)],point),
            _choose([A,B],point,upper=True))


def _right_role_bounds(key,line,roles,point):
    h = key[1]
    if h==N:
        return {},{}
    K = conic.times(h*(N-h),line)
    A = {name:F(N-h) for name,_ in roles}
    B = {tr._spectator(key):F(h)}
    return _overlap(K,A,B,point)


def _link_bounds(parent,point):
    finite,ideal,sf,si = mixed._populations(parent)
    vertices = {slot:sf*rank/N**4 for (_,rank),slot in finite.items()}
    whole = _clique(N,vertices,[(tr.MASS,N)],point)
    inner,lines,overlap = [],[],[]
    for affine,types,parts in ((False,finite,inner),(True,ideal,lines)):
        for key,slot in types.items():
            h = key[1]+int(affine)
            line = {slot:si/(N*h) if affine else sf/N**3}
            roles = _roles(key,affine)
            parts.append(_clique(h,line,roles,point))
            if not affine:
                overlap.append(_right_role_bounds(key,line,roles,point))
    internal = tuple(conic.plus(*col) for col in zip(*inner,strict=True))
    ideal_pool = tuple(conic.plus(*col) for col in zip(*lines,strict=True))
    C,M = _minus(whole[0],internal[0]),_minus(whole[1],internal[1])
    bound_lo,bound_hi = [conic.times(F(1,2),conic.plus(*col))
                         for col in zip(*overlap,strict=True)]
    right = (C,M,_choose([{},_minus(M,C),bound_lo],point),
             _choose([conic.times(F(1,2),M),bound_hi],point,upper=True))
    return dict(whole=whole,internal=internal,right=right,ideal=ideal_pool)


@cache
def _slot_degrees(sides,ideal_count,mixed_sides,is_ideal):
    histograms = set()
    for word in product(range(2),repeat=sides):
        if status._status(word)!=(ideal_count,mixed_sides):
            continue
        degrees = [int(word[i-1]!=color)+int(word[(i+1)%sides]!=color)
                   for i,color in enumerate(word) if color==int(is_ideal)]
        histograms.add(tuple(degrees.count(d) for d in range(3)))
    if len(histograms)!=1:
        raise ValueError("Cyclic polygon class does not determine the slot degrees")
    return histograms.pop()


def _weights(subset):
    a,b,c = [int(i in subset) for i in range(3)]
    return a,b-a,a-2*b+c


def _class(total,right,group):
    if group=="right":
        return right
    if group=="internal":
        return _minus(total,right)
    return total


def _residual_lower(subset,total,changes,selected,point):
    a,b,c = _weights(subset)
    p = (_choose([{},_minus(changes,total)],point) if c>0
         else conic.times(F(1,2),changes))
    all_selected = conic.plus(conic.times(a,total),conic.times(b,changes),conic.times(c,p))
    return _choose([{},conic.plus(all_selected,_minus(selected,total))],point)


def _face_lower(group,subset,point):
    ideal = group=="ideal"
    parts = []
    for name,sides,classes in (("triangle",3,status.TRIS),("quad",4,status.QUADS)):
        for j,m in classes:
            degree_slots = _slot_degrees(sides,j,m,ideal)
            count = sum(degree_slots)
            if not count:
                continue
            mass = {status._class_name(name,j,m):F(1)}
            total = conic.times(count,mass)
            right = {status._role_name(name,j,m,"right"):F(1)} if not ideal else {}
            selected = _class(total,right,group)
            outside = sum(degree_slots[k] for k in range(3) if k not in subset)
            parts.append(_choose([{},_minus(selected,conic.times(outside,mass))],point))
    total = (conic.form(residual_ideal_corner=1) if ideal else
             conic.form(large_faces=5,extra_sides=1,residual_ideal_corner=-1))
    selected = _class(total,conic.form(residual_right_corner=1),group)
    parts.append(_residual_lower(subset,total,{status.RESIDUAL:F(1)},selected,point))
    return conic.plus(*parts)


def _record(parent,point):
    pools = _link_bounds(parent,point)
    bounds = {}
    for group,(C,M,link_lo,link_hi) in pools.items():
        lower,upper = [link_lo],[link_hi]
        for subset in SETS:
            a,b,c = _weights(subset)
            free = conic.plus(conic.times(a,C),conic.times(b,M))
            rhs = _minus(_face_lower(group,subset,point),free)
            (lower if c>0 else upper).append(conic.times(F(1,c),rhs))
        bounds[group] = (_choose(lower,point),_choose(upper,point,upper=True))
    rows = {g:_minus(hi,lo) for g,(lo,hi) in bounds.items()}
    w,i,r = [bounds[g] for g in ("whole","internal","right")]
    rows["whole_upper"] = _minus(w[1],conic.plus(i[0],r[0]))
    rows["whole_lower"] = _minus(conic.plus(i[1],r[1]),w[0])
    slacks = {name:conic.value(row,point) for name,row in rows.items()}
    selected = {key:rows[key] for key in rows if slacks[key]<0}
    details = dict(n=N, uniform_lift=__doc__, dimension_scope="57",
        potential_pair_counts=list(GROUPS), degree_subsets=[list(s) for s in SETS],
        slack_original_units=slacks, added_rows=len(selected),added_variables=0,
        source_point_sha256=conic.digest_bytes(conic.canonical(point)),
        row_hashes={k:conic.digest_bytes(conic.canonical(v)) for k,v in selected.items()},
        bounds_at_source={k:[conic.value(v,point) for v in pair] for k,pair in bounds.items()},
        status="EXACT_COLORED_PAIR_SEPARATION" if selected else "NO_COLORED_PAIR_SEPARATION",
        accepted_bounds_changed=False)
    return selected,details


def extend(parent,point):
    meta = parent["metadata"]
    if any(k not in meta["moment_coordinates"] for k in (tr.BANK,status.BANK)):
        raise ValueError("The polygon status and physical mixed-edge coordinates are required")
    point = _checked_point(parent,point)
    selected,details = _record(parent,point)
    if not selected:
        return parent,details
    p = Program()
    for key,row in selected.items():
        p.ge(f"{BANK}_{key}_{details['row_hashes'][key][:16]}",row)
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(meta,**{BANK:[*meta.get(BANK,[]),details]})),details


def verify_pricing(parent,point,details):
    _,expected = _record(parent,point)
    if conic.plain(expected)!=conic.plain(details):
        raise ValueError("The reconstructed colored-link pair separation differs")
    return dict(exact_pricing_check=True,added_rows=expected["added_rows"])


def local_checks():
    # Use nonsymmetric mixed-direction frequencies within each pooled role.
    for h in range(1,8):
        assignments = list(product(range(2),repeat=h))
        multiplicities = [1+(i*i+3*i)%7 for i in range(len(assignments))]
        groups = [[j for j in range(h) if j%3==i] for i in range(min(h,3))]
        roles = [(f"m{i}",len(group)) for i,group in enumerate(groups)]
        pt = {"lines":F(sum(multiplicities))}
        for (name,_),group in zip(roles,groups,strict=True):
            pt[name] = F(sum(w*sum(bits[i] for i in group)
                         for bits,w in zip(assignments,multiplicities,strict=True)))
        C,M,lo,hi = [conic.value(q,pt) for q in _clique(h,{"lines":F(1)},roles,pt)]
        degree_counts = Counter()
        for bits,w in zip(assignments,multiplicities,strict=True):
            for i,j in combinations(range(h),2):
                degree_counts[bits[i]+bits[j]]+=w
        P = degree_counts[2]
        if not lo<=P<=hi or tuple(degree_counts[k] for k in range(3))!=(C-M+P,M-2*P,P):
            raise ValueError("Pooled direction bounds failed on a genuine colored clique")
        for d in range(h+1):
            if any(comb(d,2)<k*d-comb(k+1,2) for k in range(h)):
                raise ValueError("Integer tangent fails on a monochrome count")
    # Distinct occurrences of the same rank-two type. Including their
    # mutual pairs tests the spectator multiplicity; a third type is rank one.
    groups = (('t',(0,1)),('t',(2,3)),('u',(4,)))
    for word in product(range(2),repeat=5):
        oriented = Counter()
        actual = 0
        for t,nodes in groups:
            outside = set(range(5))-set(nodes)
            for i,j in product(nodes,outside):
                oriented[t,'K'] += 1
                oriented[t,'A'] += word[i]
                oriented[t,'B'] += word[j]
                actual += word[i]*word[j]
        total_lo = total_hi = 0
        for t in ('t','u'):
            occurrences = [nodes for typ,nodes in groups if typ==t]
            r = len(occurrences[0])
            native = sum(word[i] for nodes in occurrences for i in nodes)
            spectator = sum(sum(word)-sum(word[i] for i in nodes) for nodes in occurrences)
            point = {role:F(oriented[t,role]) for role in ('K','A','B')}
            if point['A']!=(5-r)*native or point['B']!=r*spectator:
                raise ValueError('Typed native or spectator direction has the wrong unit')
            lo,hi = _overlap({'K':F(1)},{'A':F(1)},{'B':F(1)},point)
            total_lo += conic.value(lo,point)
            total_hi += conic.value(hi,point)
        if actual%2 or not total_lo<=actual<=total_hi:
            raise ValueError('Typed right-pair overlap excludes a colored cross pair')
    # A full-rank component has no spectator direction and no right pair.
    if _right_role_bounds(('D',N),{'line':F(1)},[('native',N)],{})!=({},{}):
        raise ValueError('Full rank must not read a spectator slot')
    for C,M,S in ((8,9,3),(5,2,4),(3,6,3),(0,0,0)):
        pt = {"C":F(C),"M":F(M),"S":F(S)}
        for sub in SETS:
            a,b,c = _weights(sub)
            budget = min(a*C+b*M+c*z for z in (max(0,M-C),F(M,2)))
            row = _residual_lower(sub,{"C":F(1)},{"M":F(1)},{"S":F(1)},pt)
            if conic.value(row,pt)!=max(0,budget+S-C):
                raise ValueError("The eliminated residual slope chose the wrong endpoint")
    words = 0
    for sides in range(3,8):
        for marks in product(range(3),repeat=sides):
            # 0 and 1 are unselected/selected finite vertices; 2 is ideal.
            bits = [int(v==2) for v in marks]
            j,m = status._status(bits)
            Fcount = sides-j
            selected = marks.count(1)
            degree = [bits[i-1]+bits[(i+1)%sides] for i in range(sides)]
            if sides<=4:
                histogram = _slot_degrees(sides,j,m,False)
            for sub in SETS:
                actual = sum(v==1 and degree[i] in sub for i,v in enumerate(marks))
                if sides<=4:
                    lower = max(0,selected-sum(histogram[k] for k in range(3) if k not in sub))
                else:
                    a,b,c = _weights(sub)
                    p = max(0,m-Fcount) if c>0 else F(m,2)
                    lower = max(0,a*Fcount+b*m+c*p+selected-Fcount)
                if actual<lower:
                    raise ValueError("A selected polygon subset failed its lower bound")
            words += 1
    return dict(status="COLORED_LINK_PAIRS_LOCAL_CHECKS_PASSED",
        pooled_clique_sizes_checked=7,colored_polygon_words_checked=words,
        typed_spectator_repeated_component_colorings=32,
        six_proper_degree_subsets=True,accepted_bounds_changed=False)
