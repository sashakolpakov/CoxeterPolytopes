"""Coarse polygon payments conditioned on the largest supporting white rank.

For a threshold k, color a two-face low when all components of its COMPLETE
supporting white diagram have rank <=k, and high otherwise. This color is
the same at every incident vertex. For a chosen color add 1-a*paid over its
corners, where the existing binary coarse rule pays at least two per triangle
and one per quadrilateral. On a triangle the positive part of 3-a*p is at
most (3-2a)_+*(3-p), by convexity on 2<=p<=3; on a quadrilateral it is
at most (4-a)_+*(4-p)/3. A residual face contributes at most its number of
unpaid corners. These give a color-independent upper bound when a>=1.

The finite lower bound uses the parent's top native type T and second rank
s. For r=rank(T)<=k all corners are low. For r>k>=s a low corner either
deletes twice in T (use the actual surviving largest rank and payment) or
deletes once in T and once outside (unpaid, with n-r choices outside).
For s>k, a low corner must delete once in EACH of the only two large
components. The count is the product of their good single deletions when
all remaining ranks are <=k and zero otherwise. Total score is binom(n,2)
minus a times the sum of the complete native paid-pair counts. Thus the
high score is its exact difference with the low score for every forest.

Given nonnegative component tolls d, minimize the score plus the sum of
tolls at each occupied top state. Enumerate the one mandatory second type
and use a rank knapsack on the rest, retaining whether a third rank exceeds
k. Subtract global tolls via the actual complete type marginals. At an
unoccupied type charge a*binom(n,2): even the minimum possible score
(1-a)*binom(n,2) then yields at least binom(n,2). Capping every state's
conditional lower bound there permits exact restricted-support pricing.
At unoccupied top states use the unconditional lower bound. All resulting
rows apply to EVERY spherical forest, including ones outside the input point.

An ideal corner varies in one affine factor. Its two native marks determine
the largest surviving component inside that factor, and the spectator pieces
have total rank n-1-r. These force some colors. For uncertain colors, include
negative paid contributions for either possible color and zero for unpaid
ones. Each varying pair has multiplicity V/(r+1), in the original ideal
population units. No new variables are needed; only strictly violated exact
rows are selected at the supplied parent point.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import coarse_face_capacity as coarse, conic, shared_mixed_edges as mixed
from . import supporting_counts, surviving_rank_population as top, triangle_ratio_pricing as ranking
from .cusp_height_pricing import _checked_point
from .moments import Program


N = mixed.N
C = comb(N, 2)
BANK = "white_rank_payment"
SCORES = (F(1), F(3,2), F(2), F(3), F(4))
SOURCES = tuple(sorted(set((*top.SOURCES, *coarse.SOURCES, *ranking.SOURCES,
    "research/global_formulation/shared_mixed_edges.py", "research/global_formulation/supporting_counts.py",
    "research/global_formulation/white_rank_payment.py"))))


def _maxpart(graph, deleted):
    unvisited = set(range(len(graph))).difference(deleted)
    maximum = 0
    while unvisited:
        queue = [unvisited.pop()]
        size = 0
        while queue:
            node = queue.pop()
            size += 1
            for neighbor in graph[node]:
                if neighbor in unvisited:
                    unvisited.remove(neighbor)
                    queue.append(neighbor)
        maximum = max(maximum, size)
    return maximum


@cache
def _native(key, affine):
    graph = supporting_counts.labelled_graph(*key, affine)
    order = len(graph)
    one = Counter(_maxpart(graph, (a,)) for a in range(order)) if not affine else {}
    two, paid = Counter(), Counter()
    for a in range(order):
        distances = coarse._distances(graph, a)
        for b in range(a+1, order):
            largest = _maxpart(graph, (a,b))
            two[largest] += 1
            if order <= 17 or distances[b] <= 9:
                paid[largest] += 1
    def prefix(hist):
        values = []
        running = 0
        for k in range(N):
            running += hist.get(k, 0)
            values.append(running)
        return values
    return (prefix(one), prefix(two), prefix(paid), sum(paid.values()))


def _face_cap(a):
    row = conic.form(large_faces=5, extra_sides=1, coarse_paid_residual_finite=-1,
                     coarse_paid_residual_ideal=-1)
    for group, weight, size in (("triangle", max(F(0), 3-2*a), 3), ("quad", max(F(0), 4-a)/3, 4)):
        faces = "triangles" if group == "triangle" else "quadrilaterals"
        row = conic.plus(row, conic.times(weight, {faces:F(size), f"coarse_paid_{group}_finite":F(-1),
                                                   f"coarse_paid_{group}_ideal":F(-1)}))
    return row


def _ideal_score(t, k, high, a):
    _, pairs, paid, total_paid = _native(t, True)
    total = comb(t[1]+1, 2)
    # inside-low pairs with an unknown spectator contribution may belong to
    # either color, whereas inside-high pairs necessarily belong to high.
    unknown = N-1-t[1] > k
    if high:
        score = total-pairs[k]-a*(total_paid-paid[k])
        return score + ((1-a)*paid[k] if unknown else 0)
    return (1-a)*paid[k] if unknown else pairs[k]-a*paid[k]


def _low_parameters(t, s, u, third, k, a):
    # low score = base - a*use_all_paid*sum(native paid pairs)
    r = t[1]
    single, double, paid, _ = _native(t, False)
    if r <= k:
        return C, 1
    if s <= k:
        return double[k]-a*paid[k]+single[k]*(N-r), 0
    return (0 if third else single[k]*_native(u, False)[0][k]), 0


def _state_floor(states, known, toll, k, high, a):
    by_rank = {}
    for t in known:
        by_rank.setdefault(t[1], []).append(t)
    paid = {t:_native(t, False)[3] for t in known}
    @cache
    def packing(amount, limit, require_large, use_all):
        if amount == 0:
            return None if require_large else 0
        best = None
        for rank, types in by_rank.items():
            if rank > min(limit, amount) or (rank>k and not require_large):
                continue
            tail_options = (False,True) if rank>k else (require_large,)
            for flag in tail_options:
                tail = packing(amount-rank, limit, flag, use_all)
                if tail is not None:
                    v = min(toll[t]-a*use_all*paid[t] for t in types)+tail
                    best = v if best is None else min(best,v)
        return best
    bounds = {}
    for kind, r, s in states:
        t = kind,r
        best = C
        for u in by_rank.get(s, ()) if s else (None,):
            for third in ((False,True) if s>k else (False,)):
                fixed, all_paid = _low_parameters(t, s, u, third, k, a)
                if high:
                    fixed, all_paid = C-fixed, 1-all_paid
                rest = packing(N-r-s, s, third, all_paid)
                if rest is None:
                    continue
                value = fixed + rest + toll[t] - a*all_paid*paid[t]
                if u is not None:
                    value += toll[u]-a*all_paid*paid[u]
                best = min(best, value)
        bounds[kind,r,s] = best
    return bounds


def _tolls(known, a):
    # Hinge prices on paid pairs per unit rank. The two extremes are
    # zero tolls and exact reimbursement of every native paid pair.
    rates = {F(_native(t,False)[3], t[1]) for t in known} | {F(0)}
    return [{t:a*max(0, _native(t,False)[3]-rate*t[1]) for t in known} for rate in sorted(rates)]


def _score_row(upper, finite, ideal, sf, si, state_bounds, known, toll, a, k, high):
    unit = sf/N**3
    loose = (1-a)*C
    row = dict(upper)
    for t, slot in finite.items():
        # Sum rank/n over complete native components equals one per vertex.
        coefficient = (toll[t] if t in known else a*C)-loose*F(t[1],N)
        if coefficient:
            row[slot] = unit*coefficient
    for state, bound in state_bounds.items():
        if bound != loose:
            row[ranking._state_name(*state)] = -unit*(bound-loose)
    for t, slot in ideal.items():
        coefficient = -si*_ideal_score(t,k,high,a)/(N*(t[1]+1))
        if coefficient:
            row[slot] = coefficient
    return row


def _proposal(parent, point):
    finite, ideal, sf, si = mixed._populations(parent)
    known = {t for t,slot in finite.items() if point[slot] > 0}
    relevant_ideal = {t:si*point[slot]/(N*(t[1]+1)) for t,slot in ideal.items() if point[slot]}
    states = {st:point[ranking._state_name(*st)] for st in top._states(finite)
              if point[ranking._state_name(*st)]}
    if any((kind,r) not in known for kind,r,s in states):
        raise ValueError("A positive top state has no component population")
    unit = sf/N**3
    vertex_count = sum(F(t[1],N)*point[slot] for t,slot in finite.items())
    if sum(states.values()) != vertex_count:
        raise ValueError("Largest-component and finite populations disagree")
    forms, slacks, chosen, selected_prices = {}, {}, {}, {}
    for a in SCORES:
        upper = _face_cap(a)
        face = conic.value(upper, point)
        proposals = _tolls(known, a)
        for k in range(1, N-1):
            for high in (False,True):
                tag = "high" if high else "low"
                name = f"white_rank_{tag}_{k}_score_{a.numerator}_{a.denominator}"
                ideal_lower = sum(count*_ideal_score(t,k,high,a) for t,count in relevant_ideal.items())
                best = None
                for toll in proposals:
                    bounds = _state_floor(states,known,toll,k,high,a)
                    finite_lower = sum(states[st]*value for st,value in bounds.items())
                    finite_lower -= sum(point[finite[t]]*d for t,d in toll.items() if d)
                    slack = face-ideal_lower-unit*finite_lower
                    if best is None or slack < best[0]:
                        best = slack, bounds, toll
                slacks[name] = best[0]
                if best[0] < 0:
                    row = _score_row(upper,finite,ideal,sf,si,best[1],known,best[2],a,k,high)
                    if conic.value(row,point) != best[0]:
                        raise ValueError("Projected inequality disagrees with its exact pricing objective")
                    row_id = BANK+"_"+conic.digest_bytes(conic.canonical(row))[:16]
                    if row_id in forms and forms[row_id] != row:
                        raise ValueError("White-rank row digest collision")
                    forms[row_id] = row
                    selected_prices[name] = row_id
                    chosen[name] = {f"{key[0]}{key[1]}":v for key,v in best[2].items() if v}
    return forms,dict(ambient_dimension=N, scalar_prices_tested=len(slacks), active_top_states=len(states),
                      active_finite_types=sorted(known), thresholds=[1,N-2], payment_multipliers=SCORES,
                      selected_tolls=chosen, candidate_slacks=slacks, price_to_row=selected_prices,
                      source_point_sha256=conic.digest_bytes(conic.canonical(point)),
                      status="EXACT_WHITE_RANK_SEPARATION" if forms else "NO_VIOLATED_WHITE_RANK_PRICE",
                      uniform_lift=__doc__, accepted_bounds_changed=False,
                      selected_rows=list(forms), added_variables=0, added_scalar_rows=len(forms))


def extend(parent, point):
    meta = parent["metadata"]
    if top.BANK not in meta:
        raise ValueError("Expected the two-largest-ranks population model")
    point = _checked_point(parent, point)
    forms, details = _proposal(parent,point)
    if not forms:
        return parent, details
    p = Program()
    for name,row in forms.items():
        p.ge(name,row)
    key = BANK+"_"+conic.digest_bytes(conic.canonical(sorted(forms)))[:16]
    if key in meta or any(b["name"] in forms for b in parent["blocks"]):
        raise ValueError("An installed white-rank inequality rejected a verified feasible point")
    return conic.model(parent["variables"], [*parent["blocks"],*p.blocks], parent["equations"],
                       dict(meta, **{key:details})), details


def verify_pricing(parent, point, details):
    forms, actual = _proposal(parent, _checked_point(parent, point))
    if conic.canonical(actual) != conic.canonical(details):
        raise ValueError("The white-rank pricing replay differs from the recorded family")
    return dict(selected_rows=len(forms), negative_original_slacks=all(actual["candidate_slacks"][name]<0
                for name in actual["price_to_row"]))


def _actual_low(forest, k, a):
    tagged = []
    pieces = []
    for i,t in enumerate(forest):
        graph = supporting_counts.labelled_graph(*t)
        pieces.append(graph)
        tagged.extend((i,j) for j in range(len(graph)))
    total = 0
    for (i,x),(j,y) in combinations(tagged, 2):
        if any(len(g)>k for h,g in enumerate(pieces) if h not in (i,j)):
            continue
        left = _maxpart(pieces[i], (x,y) if i==j else (x,))
        if left>k or (i!=j and _maxpart(pieces[j],(y,))>k):
            continue
        pays = i==j and (len(pieces[i])<=17 or coarse._distances(pieces[i],x)[y]<=9)
        total += 1-a*pays
    return total


def local_checks():
    fixtures = ([("D",57)], [("A",31),("D",15),("B",11)], [("A",19)]*3,
                [("D",16),("A",16),("B",16),("A",9)])
    a = F(3,2)
    for forest in fixtures:
        t = forest[0]
        s = forest[1][1] if len(forest)>1 else 0
        st = (*t, s)
        known = set(forest)
        toll = {key:F(_native(key,False)[3],2) for key in known}
        paid = sum(_native(key,False)[3] for key in forest)
        total = C-a*paid
        for k in (7, 13, 17, 23, 39):
            exact = _actual_low(forest,k,a)
            const,allpaid = _low_parameters(t,s,forest[1] if s else None,
                any(rank>k for _,rank in forest[2:]),k,a)
            if const-a*allpaid*paid != exact:
                raise ValueError("White-rank forest score disagrees with direct mark deletion")
            for high, score in ((False,exact),(True,total-exact)):
                floor = _state_floor([st],known,toll,k,high,a)[st]
                if floor > score+sum(toll[u] for u in forest):
                    raise ValueError("Conditional remainder pricing exceeded an actual forest")
    for a in SCORES:
        for size, minimum in ((3,2), (4,1)):
            chord = max(F(0),size-a*minimum)/(size-minimum)
            for paid in range(minimum,size+1):
                if max(0,size-a*paid)>chord*(size-paid):
                    raise ValueError("The face payment chord underestimates a possible color")
    return dict(direct_forest_schemas=len(fixtures), score_identity_and_both_toll_floors=True,
                all_integer_small_face_payment_chords=True)
