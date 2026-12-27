"""Common full edge forest at finite acute-to-right corner incidences.

Take any set S of spherical component types in the fixed dimension. At a
finite acute corner with marks a,b in a common component T, follow side a.
Let H be the rooted component containing a in T-b, with remaining component
multiset A. A finite right neighbor has H as a whole component. Its other
mark c belongs to a distinct whole component P. Let B be the complete
deletion P-c. After taking H out of the common spherical edge diagram, the
remaining diagram equals A+U=B+V. Here U are the spectators outside T on
the acute end, and V are the spectators outside H,P on the right end.
Writing A0=A-B and B0=B-A as nonnegative multiset differences gives exactly
U=B0+Z, V=A0+Z. Therefore if both vertices have only types in S, then T,H,P
and the required unmatched parts A0,B0 have types in S. The common filler Z
uses ranks in S and has rank n-rank(T)-rank(B0). Conversely this rank
knapsack test constructs matching abstract finite endpoint diagrams for this
single transition, including arbitrary repeated spectators. At I2 the pooled
bond symbol 5 represents the entire m>=5 class, an allowed weakening.

Every transition failing the test has a component outside S at one of its
vertices. Each such occurrence can pay for at most n(n-1) failed transitions:
there are n(n-1) ordered corner-side incidences at its finite vertex. Charge a
failed transition to one incident exceptional occurrence, counting a side only
once at each end. The good transitions have exactly the rooted type H at
both ends. Apply the finite shared-wall pricing proof to them. Removing one
failed transition from an acute corner's nondecreasing score f(k) decreases
it by at most max(f(1),f(2)-f(1)). This bounds the complete polygon demand,
including the bad transitions, for every actual polytope. No actual vertices
are assumed to use only S. The source point selects S for pricing.

For each of four scores, the separate fixed-fiber packing tries to pay the
polygon lower demand with native acute pairs and right-end rooted slots.
An exact nonnegative packing meeting its demand verifies feasibility of that
individual capacity test. A violated global row separately proves separation.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
import warnings

from . import compact_quad_gram as rooted, conic
from . import shared_mixed_edges as mixed, supporting_counts
from .cusp_height_pricing import _checked_point
from .moments import Program

BANK = "finite_right_edge_forest"
N = mixed.N
SOURCES = tuple(sorted(set((*rooted.SOURCES,
    "research/global_formulation/supporting_counts.py",
    "research/global_formulation/finite_right_edge_forest.py"))))


@cache
def _registry():
    tables,codes = rooted._schema()
    identifiers = {code:i for i,code in enumerate(codes)}
    native = {}
    for t,(node_counts,_) in tables.items():
        for i in node_counts:
            if i in native and native[i]!=t:
                raise ValueError("One rooted type represents different whole components")
            native[i] = t
    return identifiers,native


@cache
def _deletions(t):
    """All rooted single-deletion hosts and outside branch spectra."""
    graph = supporting_counts.labelled_graph(*t)
    ids,native = _registry()
    @cache
    def branch(v,previous,b):
        return "("+"".join(sorted(str(m)+branch(w,v,b) for w,m in graph[v].items()
                                  if w not in (previous,b)))+")"
    profiles,rooted_sides = [],[]
    for b in range(t[1]):
        by_node = {a:ids[branch(a,-1,b)] for a in range(t[1]) if a!=b}
        # T is a tree. Each neighbor of b represents a different branch.
        spectrum = tuple(sorted(native[by_node[a]] for a in graph[b]))
        if sum(r for _,r in spectrum)!=t[1]-1:
            raise ValueError("Missing one of the complete edge branches")
        profiles.append(spectrum)
        sides = {}
        for a,host in by_node.items():
            outside = list(spectrum)
            outside.remove(native[host])
            sides[a] = host,tuple(outside)
        rooted_sides.append(sides)
    pairs = Counter(tuple(sorted((rooted_sides[b][a],rooted_sides[a][b])))
                    for a,b in combinations(range(t[1]),2))
    if sum(pairs.values())!=t[1]*(t[1]-1)//2:
        raise ValueError("Incomplete finite acute incidence count")
    branch.cache_clear()
    return tuple(sorted(set(profiles))),pairs


def _checker(support):
    allowed = frozenset(support)
    ranks = {r for _,r in support}
    fill = [True]+[False]*N
    for d in range(1,N+1):
        fill[d] = any(r<=d and fill[d-r] for r in ranks)
    choices = tuple((t,Counter(p)) for t in support if t[1]<N for p in _deletions(t)[0])
    @cache
    def accepts(host,outside):
        if host not in allowed:
            return False
        needed = Counter(outside)
        rank_t = 1+host[1]+sum(r for _,r in outside)
        for p,provided in choices:
            if host[1]+p[1]>N:
                continue
            # U must contain B-A, V must contain A-B; all residual
            # spectators on either end then occur in the common filler.
            acute_mandatory,right_mandatory = provided-needed,needed-provided
            if any(v not in allowed for v in acute_mandatory) or any(v not in allowed for v in right_mandatory):
                continue
            remainder = N-rank_t-sum(t[1]*v for t,v in acute_mandatory.items())
            if remainder>=0 and fill[remainder]:
                return True
        return False
    return accepts


@cache
def _table(support):
    _,native = _registry()
    sentinel = len(native)
    allowed = frozenset(support)
    accepts = _checker(support)
    tables,_ = rooted._schema()
    answer = {}
    for t,(nodes,_) in tables.items():
        pairs = Counter()
        if t in allowed:
            for (left,right),count in _deletions(t)[1].items():
                directions = tuple(sorted(i if accepts(native[i],extras) else sentinel for i,extras in (left,right)))
                pairs[directions] += count
        else:
            pairs[sentinel,sentinel] = t[1]*(t[1]-1)//2
        answer[t] = nodes,pairs
    return answer,sentinel


def _support(parent,point):
    finite,_,sf,_ = mixed._populations(parent)
    populations = {t:point[v]*sf/N**3 for t,v in finite.items()}
    if any(x<0 for x in populations.values()):
        raise ValueError("Negative finite component mass")
    return tuple(sorted(t for t,v in populations.items() if v)),populations


def _observation(support,populations):
    tables,sentinel = _table(support)
    right = [F(0)]*(sentinel+1)
    pairs = Counter()
    for t in support:
        nodes,entries = tables[t]
        for i,m in nodes.items():
            right[i] += populations[t]*(N-t[1])*m
        for edge,m in entries.items():
            pairs[edge] += populations[t]*m
    return right,pairs


def _row(parent,point,support,score,prices):
    finite,_,sf,_ = mixed._populations(parent)
    tables,sentinel = _table(support)
    cap = max(score[0],score[1]-score[0])
    if len(prices)!=sentinel+1 or prices[-1]!=cap or any(p<0 or p>cap for p in prices):
        raise ValueError("Invalid two-ended transition prices")
    allowed = frozenset(support)
    @cache
    def allowance(a,b):
        return rooted._allowance(prices[a],prices[b],score)
    row = conic.times(-1,rooted._demand(score,point))
    for t,name in finite.items():
        nodes,pairs = tables[t]
        value = (N-t[1])*sum(m*prices[i] for i,m in nodes.items())
        value += sum(m*allowance(*e) for e,m in pairs.items())
        if t not in allowed:
            value += N*(N-1)*cap
        if value:
            row[name] = value*sf/N**3
    return row


def _modes(edge,right,score):
    a,b = edge
    modes = set()
    for ends,gain in (((a,),score[0]),((b,),score[0]),((a,b),score[1])):
        if gain and all(right[i]>0 for i in ends):
            modes.add((ends,gain))
    return sorted(modes)


def _check_packing(right,pairs,score,packing):
    used = Counter()
    spent = Counter()
    value = F(0)
    for edge,ends,amount in packing:
        edge,ends = tuple(edge),tuple(ends)
        if edge not in pairs or amount<=0 or not any(k==ends for k,_ in _modes(edge,right,score)):
            raise ValueError("Unknown fixed-fiber allocation")
        value += amount*score[len(ends)-1]
        used[edge] += amount
        for i in ends:
            spent[i] += amount
    if any(x>pairs[e] for e,x in used.items()) or any(x>right[i] for i,x in spent.items()):
        raise ValueError("Fixed-fiber packing exceeds a native incidence supply")
    return value


def _packing(right,pairs,score):
    """Numerically propose positive modes, then allocate native masses over Q."""
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import coo_matrix
    modes = [(edge,ends,gain) for edge in sorted(pairs) for ends,gain in _modes(edge,right,score)]
    if not modes:
        return []
    edge_ids = {edge:i for i,edge in enumerate(sorted({e for e,_,_ in modes}))}
    roots = sorted({i for _,ends,_ in modes for i in ends})
    root_ids = {v:i+len(edge_ids) for i,v in enumerate(roots)}
    ii,jj = [],[]
    for j,(edge,ends,_) in enumerate(modes):
        for i in (edge_ids[edge],*(root_ids[v] for v in ends)):
            ii.append(i)
            jj.append(j)
    bounds = [pairs[e] for e in edge_ids]+[right[i] for i in roots]
    scale = max(bounds)
    matrix = coo_matrix(([1]*len(ii),(ii,jj)),shape=(len(bounds),len(modes))).tocsr()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",OptimizeWarning)
        solution = linprog([-g for _,_,g in modes],A_ub=matrix,b_ub=[float(v/scale) for v in bounds],
                           method="highs-ds",options={"threads":1,"time_limit":25})
    approximate = [0.]*len(modes) if solution.x is None else solution.x
    remaining = pairs.copy()
    available = list(right)
    applied = Counter()
    def assign(j,proposal=None):
        edge,ends,_ = modes[j]
        bound = min([remaining[edge],*[available[i]/m for i,m in Counter(ends).items()]])
        amount = bound if proposal is None else min(bound,proposal)
        if amount>0:
            remaining[edge] -= amount
            for i in ends:
                available[i] -= amount
            applied[edge,ends] += amount
    for j in sorted(range(len(modes)),key=lambda i:-approximate[i]):
        if approximate[j]>0:
            assign(j,F(float(approximate[j])).limit_denominator(10**10)*scale)
    for j in sorted(range(len(modes)),key=lambda i:(-modes[i][2],-approximate[i])):
        assign(j)
    return [(e,ends,v) for (e,ends),v in sorted(applied.items())]


def _record(parent,point,witnesses):
    support,populations = _support(parent,point)
    right,pairs = _observation(support,populations)
    rows,checks = {},[]
    for score,(prices,packing) in zip(rooted.SCORES,witnesses,strict=True):
        row = _row(parent,point,support,score,prices)
        row_id = BANK+"_"+conic.digest_bytes(conic.canonical(row))[:16]
        slack = conic.value(row,point)
        demand = conic.value(rooted._demand(score,point),point)
        value = _check_packing(right,pairs,score,packing)
        if value>demand+slack:
            raise ValueError("A source primal packing contradicts its dual bound")
        if slack<0:
            rows[row_id] = row
        checks.append(dict(score=score,row_id=row_id,source_slack=slack,polygon_demand=demand,
                           packing_value=value,exact_fiber_witness=value>=demand,
                           tolls=prices,packing=packing))
    every = all(c["exact_fiber_witness"] for c in checks)
    state = "EXACT_EDGE_FOREST_SEPARATION" if rows else "EXACT_SCORE_FIBERS_FEASIBLE" if every else "EDGE_FOREST_PRICING_INCONCLUSIVE"
    details = dict(n=N,native_support=support,source_point_sha256=conic.digest_bytes(conic.canonical(point)),
                   scores=checks,status=state,added_variables=0,added_scalar_rows=len(rows),
                   uniform_lift=__doc__,accepted_bounds_changed=False)
    return rows,details


def extend(parent,point):
    point = _checked_point(parent,point)
    support,populations = _support(parent,point)
    right,pairs = _observation(support,populations)
    witnesses = []
    for score in rooted.SCORES:
        prices = rooted._prices(right,pairs,score)
        prices[-1] = F(max(score[0],score[1]-score[0]))
        witnesses.append((prices,_packing(right,pairs,score)))
    rows,details = _record(parent,point,witnesses)
    if not rows:
        return parent,details
    p = Program()
    for name,row in rows.items():
        p.ge(name,row)
    key = BANK+"_"+conic.digest_bytes(conic.canonical(list(rows)))[:16]
    if key in parent["metadata"]:
        raise ValueError("Repeated edge-cut family excludes a registered feasible point")
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{key:details})),details


def verify_pricing(parent,point,details):
    witnesses = [([F(x) for x in item["tolls"]],[(e,h,F(v)) for e,h,v in item["packing"]])
                 for item in details["scores"]]
    _,expected = _record(parent,point,witnesses)
    if conic.plain(expected)!=conic.plain(details):
        raise ValueError("Full-forest source support, primal packing or global row failed exact replay")
    return dict(two_ended_rank_packing=True,source_marginals_and_prices_verified=True)


def local_checks():
    support = (("A",1),("A",5),("A",17),("D",5),("D",57))
    tables,sentinel = _table(support)
    if tables["D",57][1]!=Counter({(sentinel,sentinel):57*56//2}):
        raise ValueError("A right endpoint was admitted with a required branch rank at least 19")
    # A5 admits an edge with A1 as host and A3 as the other branch:
    # the opposite mark of a second A5 can delete to A1+A3. On the
    # left the additional A1 is a spectator, the rest fills with A1s.
    accepts = _checker(support)
    if not accepts(("A",1),(("A",3),)) or accepts(("A",1),(("A",25),)):
        raise ValueError("Exact spectator cancellation failed")
    # A and B coincide, the marked hosts fit, and the residual rank is
    # 53. The even allowed ranks cannot fill it.
    if _checker((("A",2),("A",4)))(("A",2),(("A",1),)):
        raise ValueError("A nonintegral spectator packing was accepted")
    for t in mixed._types(False):
        spectra,_ = _deletions(t)
        if {sum(r for _,r in spectrum) for spectrum in spectra}!={t[1]-1}:
            raise ValueError("Complete finite deletion spectrum has incorrect rank")
    return dict(full_deletion_rank_checked=True,rooted_component_coverage=len(tables),
                spectator_cancellation=True,full_D57_excluded_on_fixture_support=True)
