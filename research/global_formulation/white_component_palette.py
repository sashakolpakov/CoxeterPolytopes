"""Condition polygon payments on a complete class of supporting white diagrams.

A palette specifies a closed rank interval and optionally requires every
component to be a simple-bond path or to have only simple bonds. Color a
two-face by whether all of its supporting components belong to this palette.
An empty remainder passes. The inherited coarse triangle/quad theorem and
white_rank_payment's chord bounds apply to either color.

For a finite native component T, let b indicate palette membership, g count
single deletions passing the palette, d count passing double deletions, and
p count paid passing double deletions. Give T the polynomial

                b + g z + (d-a p) z²  modulo z³.

The quadratic coefficient of the product over a finite forest equals the
total low-corner score. Distinct-component marks occur as products of the
linear coefficients and are unpaid; two marks of the same component use
its quadratic coefficient. Other whole components must all pass. Subtract
from the total score to obtain the high score.

For a top-type / second-rank population, unbounded rank packing minimizes
the score plus component tolls exactly over its admissible known types.
For each rank and leading polynomial coefficients (b,g) retain both the
minimum additive toll and the minimum toll plus signed quadratic coefficient.
Multiplication by a component has constant term zero or one, so these two
entries suffice for the recurrence and no full forests are enumerated. Any
unknown native type has toll a*binom(n,2), so a state lower bound capped
at binom(n,2) applies unchanged to arbitrary native forests. All physical
component occurrence tolls are then subtracted in the original coordinates.

For pricing, realize the source's finite FIRST moments and top states using
its actual acyclic residual rank flows. Distribute unnamed types at each rank
according to their remaining physical marginal proportions. The expected
product polynomial is evaluated by conditional expectations along the DAG.
One such first-moment lift with a distinguished top occurrence supplies an
upper bound on every finite price here: the per-state lower inequality
holds for every choice of this occurrence, including all choices in a tie.
This sampling law is only a pricing screen and implies no geometric
realization. The retained inequalities use the uniform forest bound above.

At a cusp the varying factor's surviving pieces must pass individually;
other factors have total rank n-1-r. Treat unobserved spectator constraints
conservatively. Unknown ideal types may always pay the universal negative
part of their entire native coarse census. Use V/(r+1) per varying pair.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb

from . import coarse_face_capacity as coarse, conic, shared_mixed_edges as mixed
from . import supporting_counts, surviving_rank_population as top, triangle_ratio_pricing as ranking
from . import white_rank_payment as white
from .cusp_height_pricing import _checked_point
from .moments import Program


N, C = mixed.N, comb(mixed.N,2)
BANK = "white_component_palette"
SOURCES = tuple(sorted(set((*white.SOURCES, "research/global_formulation/white_component_palette.py"))))
MODES = ("all", "simple", "path")
# All interval/mode scores are screened. Limit the subsequent rank DP to
# the most violated distinct source signatures in each color and mode.
FINALISTS = 10


def _signature(graph, deleted):
    remaining = set(range(len(graph))).difference(deleted)
    light, path = True, True
    sizes = []
    while remaining:
        queue = [remaining.pop()]
        size = 0
        while queue:
            v = queue.pop()
            size += 1
            degree = 0
            for u,lab in graph[v].items():
                if u in deleted:
                    continue
                degree += 1
                light &= lab == 3
                if u in remaining:
                    remaining.remove(u)
                    queue.append(u)
            path &= degree <= 2
        sizes.append(size)
    return min(sizes,default=N+1), max(sizes,default=0), light, light and path


@cache
def _census(t, affine):
    graph = supporting_counts.labelled_graph(*t,affine)
    order = len(graph)
    one,two = Counter(),Counter()
    native = _signature(graph,()) if not affine else None
    for i in range(order):
        if not affine:
            one[_signature(graph,(i,))] += 1
        distances = coarse._distances(graph,i)
        for j in range(i+1,order):
            sig = _signature(graph,(i,j))
            two[sig, order<=17 or distances[j]<=9] += 1
    return native,one,two


def _accept(sig,pal):
    lo,hi,mode = pal
    return sig[0]>=lo and sig[1]<=hi and (mode=="all" or sig[2 if mode=="simple" else 3])


@cache
def _poly(t,pal,affine=False):
    native,one,two = _census(t,affine)
    good = [(paid,count) for (sig,paid),count in two.items() if _accept(sig,pal)]
    return (int(native is not None and _accept(native,pal)), sum(v for s,v in one.items() if _accept(s,pal)),
            sum(count for _,count in good), sum(count for paid,count in good if paid))


@cache
def _paid(t,affine=False):
    return coarse.paid_pairs(*t,affine)


def _mul(v,w):
    b,g,d,p = v
    e,h,f,q = w
    return b*e, g*e+b*h, d*e+g*h+b*f, p*e+b*q


def _mean(terms):
    out = [F(0)]*4
    for weight,vector in terms:
        for j,x in enumerate(vector):
            out[j] += weight*x
    return tuple(out)


def _law(point,finite,states):
    used = Counter()
    for (kind,r,_),mass in states.items():
        used[kind,r] += mass
    ranks = defaultdict(dict)
    for t,slot in finite.items():
        left = point[slot]-used[t]
        if left<0:
            raise ValueError("Top-state types overconsume a first moment")
        if left:
            ranks[t[1]][t] = left
    anon = {r:tuple((m/sum(group.values()),t) for t,m in group.items()) for r,group in ranks.items()}
    shares = {}
    for q,d in top._nodes(states):
        if d>1:
            take = point[f"finite_remainder_{q}_{d}_take"]
            skip = point[f"finite_remainder_{q}_{d}_skip"]
            if take+skip:
                shares[q,d] = take/(take+skip)
    return anon,shares


def _finite_lift(states,law,polys):
    anon,shares = law
    choices = {r:_mean((p,polys[t]) for p,t in group) for r,group in anon.items()}
    @cache
    def tail(node):
        if node is None:
            return (1,0,0,0)
        q,d = node
        if d==1:
            out = (1,0,0,0)
            for _ in range(q):
                out = _mul(out,choices[1])
            return out
        take = shares[node]
        a,b = top._transitions(q,d)
        parts = []
        if take:
            parts.append((take,_mul(choices[d],tail(a))))
        if take<1:
            parts.append((1-take,tail(b)))
        return _mean(parts)
    corners,paid = 0,0
    for (kind,r,s),mass in states.items():
        v = polys[kind,r]
        if s:
            v = _mul(v,_mul(choices[s],tail(top._node(N-r-s,s))))
        corners += mass*v[2]
        paid += mass*v[3]
    return corners,paid


def _ideal(t,pal,high,a):
    d,p = _poly(t,pal,True)[2:]
    paid_all = _paid(t,True)
    # Every possible spectator deletion passes if its total rank is zero,
    # or for the unrestricted interval [1,hi] if it is at most hi.
    lo,hi,mode = pal
    rest = N-1-t[1]
    uncertain = rest>0 and (lo!=1 or mode!="all" or rest>hi)
    if high:
        return comb(t[1]+1,2)-d-a*(paid_all-p) + ((1-a)*p if uncertain else 0)
    return (1-a)*p if uncertain else d-a*p


def _append(table, poly, price, sign):
    b,g,z = poly
    out = {}
    for (oldb,oldg),(oldprice,oldscore) in table.items():
        key = oldb*b, oldg*b+oldb*g
        cost = oldprice+price
        score = (oldscore if b else oldprice)+price + sign*(oldg*g+oldb*z)
        if key in out:
            cost = min(cost,out[key][0])
            score = min(score,out[key][1])
        out[key] = cost,score
    return out


def _merge(dest,source):
    for key,entry in source.items():
        if key in dest:
            old = dest[key]
            dest[key] = min(old[0],entry[0]),min(old[1],entry[1])
        else:
            dest[key] = entry


def _bounds(states,known,polys,toll,high,a):
    sign = -1 if high else 1
    by_rank = defaultdict(list)
    for key in known:
        b,g,d,p = polys[key]
        fee = toll[key] - (a*_paid(key) if high else 0)
        by_rank[key[1]].append(((b,g,d-a*p),fee))
    @cache
    def rest(q,limit):
        if q==0:
            return {(1,0):(0,0)}
        out = {}
        for r,offers in by_rank.items():
            if r<=min(q,limit):
                for poly,cost in offers:
                    _merge(out,_append(rest(q-r,limit),poly,cost,sign))
        return out
    floors = {}
    for kind,r,s in states:
        t = kind,r
        b,g,d,p = polys[t]
        candidates = rest(N-r-s,s)
        if s:
            occupied = {}
            for poly,cost in by_rank[s]:
                _merge(occupied,_append(candidates,poly,cost,sign))
            candidates = occupied
        known_cases = _append(candidates,(b,g,d-a*p),toll[t]-(a*_paid(t) if high else 0),sign)
        floors[kind,r,s] = min([C,*[(C if high else 0)+v for _,v in known_cases.values()]])
    return floors


def _price_bank(known,a):
    rates = {F(_paid(t),t[1]) for t in known} | {F(0)}
    return [{t:a*max(F(0),_paid(t)-rate*t[1]) for t in known} for rate in sorted(rates)]


def _project(upper,finite,ideal,sf,si,bounds,known,known_ideal,toll,pal,high,a):
    unit = sf/N**3
    loose = (1-a)*C
    row = dict(upper)
    for t,slot in finite.items():
        fee = toll[t] if t in known else a*C
        value = unit*(fee-loose*F(t[1],N))
        if value:
            row[slot] = value
    for state,value in bounds.items():
        if value!=loose:
            row[ranking._state_name(*state)] = -unit*(value-loose)
    for t,slot in ideal.items():
        floor = _ideal(t,pal,high,a) if t in known_ideal else (1-a)*_paid(t,True)
        if floor:
            row[slot] = -si*floor/(N*(t[1]+1))
    return row


def _search(parent,point):
    finite,ideal,sf,si = mixed._populations(parent)
    unit = sf/N**3
    known = tuple(sorted(t for t,v in finite.items() if point[v]))
    known_ideal = tuple(sorted(t for t,v in ideal.items() if point[v]))
    states = {st:point[ranking._state_name(*st)] for st in top._states(finite)
              if point[ranking._state_name(*st)]}
    law = _law(point,finite,states)
    total = C*sum(states.values())
    full_paid = sum(point[finite[t]]*_paid(t) for t in known)
    ideal_units = {t:si*point[ideal[t]]/(N*(t[1]+1)) for t in known_ideal}
    upper = {a:white._face_cap(a) for a in white.SCORES}
    value = {a:conic.value(v,point) for a,v in upper.items()}
    banks = {a:_price_bank(known,a) for a in white.SCORES}
    shortlist = defaultdict(list)
    seen = set()
    priced_schemas = promising = 0
    for mode in MODES:
        for lo in range(1,N-1):
            for hi in range(lo,N-1):
                pal = lo,hi,mode
                polys = {t:_poly(t,pal) for t in known}
                ideal_data = tuple((_poly(t,pal,True)[2:],
                    N-1-t[1]>0 and (lo!=1 or mode!="all" or N-1-t[1]>hi)) for t in known_ideal)
                sig = mode,tuple(polys.values()),ideal_data
                if sig in seen:
                    continue
                seen.add(sig)
                low,paid = _finite_lift(states,law,polys)
                for high in (False,True):
                    corners,p = (total-low,full_paid-paid) if high else (low,paid)
                    for a in white.SCORES:
                        priced_schemas += 1
                        ideal_floor = sum(u*_ideal(t,pal,high,a) for t,u in ideal_units.items())
                        estimate = value[a]-unit*(corners-a*p)-ideal_floor
                        if estimate < 0:
                            promising += 1
                            shortlist[mode,high].append((estimate,pal,a,ideal_floor))
    forms,checks = {},[]
    for (_,high),bucket in sorted(shortlist.items()):
        for estimate,pal,a,ideal_floor in sorted(bucket)[:FINALISTS]:
            polys = {t:_poly(t,pal) for t in known}
            best = None
            for toll in banks[a]:
                bounds = _bounds(states,known,polys,toll,high,a)
                lower = sum(m*bounds[st] for st,m in states.items())
                lower -= sum(point[finite[t]]*fee for t,fee in toll.items())
                slack = value[a]-unit*lower-ideal_floor
                if best is None or slack<best[0]:
                    best = slack,bounds,toll
            slack,bounds,toll = best
            if slack<estimate:
                raise ValueError("Conditional dual price beats a compatible source lifting")
            row_id = None
            if slack<0:
                row = _project(upper[a],finite,ideal,sf,si,bounds,known,known_ideal,toll,pal,high,a)
                if conic.value(row,point)!=slack:
                    raise ValueError("The full palette inequality fails exact original-coordinate replay")
                row_id = BANK+"_"+conic.digest_bytes(conic.canonical(row))[:16]
                if row_id in forms and forms[row_id]!=row:
                    raise ValueError("Palette row digest collision")
                forms[row_id] = row
            checks.append(dict(palette=pal,high=high,score=a,screening_slack=estimate,
                exact_dual_slack=slack,row_id=row_id,tolls=[[t,v] for t,v in sorted(toll.items()) if v]))
    return forms,dict(n=N,complete_rank_intervals=comb(N-1,2),component_families=MODES,
        source_signature_groups=len(seen),screened_score_color_groups=priced_schemas,
        positive_screen_opportunities=promising,pricing_finalists=len(checks),
        promising_groups_outside_finalist_budget=promising-len(checks),finalists_per_mode_per_color=FINALISTS,
        source_support=known,source_ideal_support=known_ideal,uniform_lift=__doc__,checks=checks,
        exact_source_point_sha256=conic.digest_bytes(conic.canonical(point)),
        status="EXACT_PALETTE_SEPARATION" if forms else "NO_VIOLATED_FINALIST_PALETTE_PRICE",
        accepted_bounds_changed=False,added_variables=0,added_scalar_rows=len(forms))


def extend(parent,point):
    if top.BANK not in parent["metadata"]:
        raise ValueError("The complete top-state populations are required")
    forms,details = _search(parent,_checked_point(parent,point))
    if not forms:
        return parent,details
    p = Program()
    for name,row in forms.items():
        p.ge(name,row)
    key = BANK+"_"+conic.digest_bytes(conic.canonical(sorted(forms)))[:16]
    if key in parent["metadata"] or any(b["name"] in forms for b in parent["blocks"]):
        raise ValueError("An installed palette inequality rejects a verified feasible point")
    return conic.model(parent["variables"], [*parent["blocks"],*p.blocks], parent["equations"],
                       dict(parent["metadata"],**{key:details})),details


def verify_pricing(parent,point,details):
    forms,actual = _search(parent,_checked_point(parent,point))
    if conic.canonical(details)!=conic.canonical(actual):
        raise ValueError("The palette pricing record differs on replay")
    return dict(exact_original_rows=True,selected_rows=len(forms))


def local_checks():
    # Compare the truncated generating product with direct explicit mark
    # deletion, including across two distinct exceptional native types.
    from itertools import combinations
    fixtures = ([("A",17),("D",5),("A",1)], [("B",7),("E",6),("D",4)],
                [("A",11),("A",11),("I",2),("A",1)])
    for forest in fixtures:
        graphs = [supporting_counts.labelled_graph(*t) for t in forest]
        marks = [(i,a) for i,g in enumerate(graphs) for a in range(len(g))]
        for pal in ((1,9,"all"),(3,20,"all"),(1,20,"simple"),(2,13,"path")):
            v = (1,0,0,0)
            for t in forest:
                v = _mul(v,_poly(t,pal))
            count = paid = 0
            for (i,u),(j,w) in combinations(marks,2):
                terms = [(u,w) if h==i==j else (u,) if h==i else (w,) if h==j else ()
                         for h in range(len(graphs))]
                if all(_accept(_signature(g,ds),pal) for g,ds in zip(graphs,terms,strict=True)):
                    count += 1
                    paid += i==j and (len(graphs[i])<=17 or coarse._distances(graphs[i],u)[w]<=9)
            if (count,paid)!=v[2:]:
                raise ValueError("The palette product disagrees with direct native mark deletion")
    forest = [("A",19)]*3
    t = forest[0]
    state = (*t,19)
    for pal in ((1,17,"path"),(10,40,"all")):
        polys = {t:_poly(t,pal)}
        v = _mul(polys[t],_mul(polys[t],polys[t]))
        for high in (False,True):
            a = F(3,2)
            score = v[2]-a*v[3]
            if high:
                score = C-3*a*_paid(t)-score
            bound = _bounds([state],[t],polys,{t:F(2)},high,a)[state]
            if bound!=min(C,6+score):
                raise ValueError("The conditional palette DP miscounts a forced typed forest")
    # A varying affine A5 with affine A51 spectator: each spectator deletion
    # leaves an A51 path. Check the conservative unknown-spectator branch
    # against the actual color, including an empty accepted fiber.
    varying = ("A",5)
    for pal in ((1,55,"path"),(3,55,"all"),(1,20,"simple"),(1,55,"all")):
        d,p = _poly(varying,pal,True)[2:]
        if not _accept((51,51,True,True),pal):
            d=p=0
        for a in (F(3,2),F(4)):
            low = d-a*p
            high = comb(6,2)-a*_paid(varying,True)-low
            if _ideal(varying,pal,False,a)>low or _ideal(varying,pal,True,a)>high:
                raise ValueError("A product cusp violates its conservative varying-factor bound")
    return dict(direct_forests=len(fixtures),palette_modes=MODES,both_signed_rank_packing_floors=True,
                complete_affine_product_multiplicities=True)
