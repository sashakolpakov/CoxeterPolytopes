"""Match the rooted shared wall at finite acute-to-right polygon transitions.

Fix a triangle or quadrilateral, with common supporting whites W. At a
finite acute corner the two marked walls a,b lie in the same component T
of the spherical vertex diagram, by the spherical inverse-Gram angle
formula. At the next corner along side a the diagram of W+a is unchanged.
In it, the marked a lies in the rooted component of T-b containing a.
If this next corner is finite and right, its second mark is in a different
component from a, by the same angle formula. Thus the entire rooted
component of a in W+a is a WHOLE rooted spherical component at that
neighbor. This also applies at the other end of the corner, with a,b
reversed. Spectator components of either vertex may be arbitrary.

Give each rooted type h a nonnegative toll u(h). Score an acute corner
by f(k), where k=0,1,2 is its number of neighboring finite right corners
and f(0)=0. A native acute pair with rooted deletions h,g pays at most

  max(0, f(1)-u(h), f(1)-u(g), f(2)-u(h)-u(g))

after subtracting the tolls of its actual right neighbors. The right
ends pay their tolls separately. At a tagged node a of a whole rank-r
component of a finite vertex, there are exactly n-r right corners
containing a: mark a node outside its component. Each such corner can
pay the toll of a towards only one adjacent corner, along its side a.
Thus a component's toll budget is (n-r) times the sum over its nodes.
Each unordered same-component marked pair also defines a unique corner.
These budgets are shared by every triangle and quadrilateral.

To bound demand, consider every cyclic word of finite acute, finite right
and ideal corners for each polygon status. The angle sum permits at most
one right corner on a triangle, and at most three on a quadrilateral.
Compute a linear minorant of the word score as a function of its number
of right corners. For example f=(0,1,3) gives compact demands 2R and R
on triangles and quadrilaterals respectively. Three right angles require
both rooted deletions of the sole acute corner at its two right neighbors.

All rooted spherical types through dimension 57 are used, including every
native marked pair and all mixed polygon statuses. Coxeter bond labels in
the single rank-two pool I2(m), m>=5, are identified with the symbol 5.
This can identify formerly different rooted types and preserves equality
at every shared wall. The proof and multiplicities apply in any dimension.
The numerical toll proposal only selects valid rational inequalities.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
import warnings

from . import conic, polygon_vertex_status as status, shared_mixed_edges as mixed, supporting_counts
from .cusp_height_pricing import _checked_point
from .moments import Program

BANK = "finite_shared_right_hosts"
SCORES = ((0,1), (1,1), (1,2), (1,3))
SOURCES = tuple(sorted(set((*status.SOURCES,*mixed.SOURCES,
    "research/global_formulation/compact_quad_gram.py",
    "research/global_formulation/finite_angle_spectrum.py",
    "research/global_formulation/polygon_vertex_status.py",
    "research/global_formulation/cusp_height_pricing.py"))))


def _root_forms(kind,rank):
    graph = supporting_counts.labelled_graph(kind,rank)
    @cache
    def branch(root,previous,deleted):
        return "("+"".join(sorted(str(label)+branch(neighbor,root,deleted)
            for neighbor,label in graph[root].items() if neighbor not in (previous,deleted)))+")"
    whole = [branch(a,-1,-1) for a in range(rank)]
    pairs = Counter(tuple(sorted((branch(a,-1,b),branch(b,-1,a))))
                    for a,b in combinations(range(rank),2))
    return Counter(whole),pairs


@cache
def _schema():
    # Give isomorphism classes of rooted labelled trees short canonical
    # identifiers. The identifications are exact in the pooled alphabet.
    raw = {t:_root_forms(*t) for t in mixed._types(False)}
    codes = sorted({code for whole,_ in raw.values() for code in whole})
    index = {v:i for i,v in enumerate(codes)}
    tables = {}
    for t,(whole,pairs) in raw.items():
        rooted = {index[k]:count for k,count in whole.items()}
        host_pairs = {(index[a],index[b]):count for (a,b),count in pairs.items()}
        if sum(rooted.values())!=t[1] or 2*sum(host_pairs.values())!=t[1]*(t[1]-1):
            raise ValueError("A spherical host inventory lost a node or pair")
        tables[t] = rooted,host_pairs
    return tables,codes


def _envelopes(score):
    # A=finite acute, R=finite right, I=ideal.
    words = {}
    for length,name in ((3,"triangle"),(4,"quad")):
        for word in product("ARI",repeat=length):
            right,ideal = word.count("R"),word.count("I")
            if right>=2*(length-2):
                continue
            mixed_sides = sum((v=="I")!=(word[i-1]=="I") for i,v in enumerate(word))
            value = sum((0,*score)[int(word[i-1]=="R")+int(word[(i+1)%length]=="R")]
                        for i,v in enumerate(word) if v=="A")
            summary = words.setdefault((name,ideal,mixed_sides),{})
            summary[right] = min(summary.get(right,value),value)
    answer = {}
    for group,table in words.items():
        candidates = set()
        for (a,ya),(b,yb) in combinations(sorted(table.items()),2):
            slope = F(yb-ya,b-a)
            intercept = ya-slope*a
            if all(slope*r+intercept<=val for r,val in table.items()):
                candidates.add((slope,intercept))
        if len(table)==1:
            candidates.add((F(0),F(min(table.values()))))
        if not candidates:
            raise ValueError("Missing a supporting line for a polygon status")
        answer[group] = sorted(candidates)
    return answer


def _demand(score,point):
    form = {}
    for (group,j,m),lines in _envelopes(score).items():
        name = status._class_name(group,j,m)
        right = status._role_name(group,j,m,"right")
        slope,intercept = max(lines,key=lambda z:z[0]*point.get(right,F(0))+z[1]*point[name])
        if slope:
            if right not in point:
                raise ValueError("An occupied right-corner status has no parent slot")
            form[right] = slope
        if intercept:
            form[name] = intercept
    return form


def _allowance(a,b,score):
    one,two = score
    return max(0,one-a,one-b,two-a-b)


def _pricing_observation(populations):
    tables,codes = _schema()
    right = [F(0)]*len(codes)
    pairs = Counter()
    for t,count in populations.items():
        if count<0:
            raise ValueError("Negative physical component mass")
        if count:
            rooted,host_pairs = tables[t]
            for i,m in rooted.items():
                right[i] += (mixed.N-t[1])*m*count
            for pair,m in host_pairs.items():
                pairs[pair] += m*count
    return right,pairs


def _prices(right,pairs,score):
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    from scipy.sparse import coo_matrix

    one,two = score
    cap = max(one,two-one)
    # Give zero-cost rooted right types their maximal useful price. Leave
    # unused positive-cost coordinates at zero, including a full-rank host
    # which cannot actually pay a tagged right corner.
    base = [F(cap if price==0 else 0) for price in right]
    roots = sorted({i for edge in pairs for i in edge if right[i]>0})
    if not roots:
        return base
    cols = {i:j for j,i in enumerate(roots)}
    edges = sorted(pairs)
    ii,jj,vv,rhs = [],[],[],[]
    for h,(a,b) in enumerate(edges,len(roots)):
        for target,indices in ((one,(a,)),(one,(b,)),(two,(a,b))):
            remaining = target-sum(base[i] for i in indices if i not in cols)
            if remaining<=0:
                continue
            row = len(rhs)
            rhs.append(-float(remaining))
            ii.append(row); jj.append(h); vv.append(-1)
            for i in indices:
                if i in cols:
                    ii.append(row); jj.append(cols[i]); vv.append(-1)
    obj = [right[i] for i in roots]+[pairs[e] for e in edges]
    scale = max(obj)
    matrix = coo_matrix((vv,(ii,jj)),shape=(len(rhs),len(obj))).tocsr()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",OptimizeWarning)
        result = linprog(np.array([float(v/scale) for v in obj]),A_ub=matrix,b_ub=rhs,
                         bounds=[(0,cap)]*len(roots)+[(0,two)]*len(edges),method="highs-ds",
                         options={"threads":1,"time_limit":25})
    if result.x is not None:
        for i in roots:
            base[i] = min(F(cap),max(F(0),F(float(result.x[cols[i]])).limit_denominator(10000)))
    return base


def _row(parent,point,prices,score):
    finite,_,sf,_ = mixed._populations(parent)
    tables,codes = _schema()
    cap = max(score[0],score[1]-score[0])
    if len(prices)!=len(codes) or any(u<0 or u>cap for u in prices):
        raise ValueError("Invalid original rooted type price")
    @cache
    def cost(a,b):
        return _allowance(prices[a],prices[b],score)
    form = conic.times(-1,_demand(score,point))
    for t,name in finite.items():
        rooted,pairs = tables[t]
        amount = (mixed.N-t[1])*sum(count*prices[i] for i,count in rooted.items())
        amount += sum(count*cost(a,b) for (a,b),count in pairs.items())
        if amount:
            form[name] = amount*sf/mixed.N**3
    return form


def _record(parent,point,bank):
    rows,checked = {},[]
    _,codes = _schema()
    for score,prices in zip(SCORES,bank,strict=True):
        row = _row(parent,point,prices,score)
        slack = conic.value(row,point)
        name = BANK+"_"+conic.digest_bytes(conic.canonical(row))[:16]
        if slack<0:
            rows[name] = row
        checked.append(dict(score=list(score),row_id=name,source_slack=slack,tolls=prices))
    info = dict(n=mixed.N,rooted_types=len(codes),root_registry_sha256=conic.digest_bytes(conic.canonical(codes)),
                scores=checked,source_point_sha256=conic.digest_bytes(conic.canonical(point)),
                added_scalar_rows=len(rows),added_variables=0,uniform_lift=__doc__,
                status="EXACT_RIGHT_HOST_SEPARATION" if rows else "NO_RIGHT_HOST_SEPARATION_FOUND",
                accepted_bounds_changed=False)
    return rows,info


def extend(parent,point):
    point = _checked_point(parent,point)
    finite,_,sf,_ = mixed._populations(parent)
    right,pairs = _pricing_observation({t:point[v]*sf/mixed.N**3 for t,v in finite.items()})
    bank = [_prices(right,pairs,score) for score in SCORES]
    rows,info = _record(parent,point,bank)
    if not rows:
        return parent,info
    p = Program()
    for name,row in rows.items():
        p.ge(name,row)
    key = BANK+"_"+conic.digest_bytes(conic.canonical(list(rows)))[:16]
    if key in parent["metadata"]:
        raise ValueError("A previously installed family rejected a feasible parent point")
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{key:info})),info


def verify_pricing(parent,point,details):
    _,expected = _record(parent,point,[[F(x) for x in item["tolls"]] for item in details["scores"]])
    if conic.plain(expected)!=conic.plain(details):
        raise ValueError("Right-host price, row or exact separation failed replay")
    return dict(whole_host_coverage=True,exact_source_slacks=True)


def local_checks():
    tables,codes = _schema()
    for score in SCORES:
        envelopes = _envelopes(score)
        if len(envelopes)!=10:
            raise ValueError("Incomplete triangle or quadrilateral color census")
        for p in (F(0),F(1,2),F(2)):
            for q in (F(0),F(1,3),F(3)):
                budget = _allowance(p,q,score)
                if any((0,*score)[len(s)]>budget+sum((p,q)[j] for j in s)
                       for s in ((),(0,),(1,),(0,1))):
                    raise ValueError("Toll budget lost a choice of right neighbors")
    if (F(1),F(0)) not in _envelopes((1,3))["quad",0,0]:
        raise ValueError("All-finite quadrilateral score must dominate its right count")
    # Delete node b of A_r; the i<b rooted host is precisely the marked A_b
    # initial segment and analogously at the other end. Check independently
    # against explicit left- and right-arm lengths, including repeated hosts.
    def path(left,right):
        def arm(n):
            return "("+"3("*n+")"*(n+1)
        children = sorted("3"+arm(n-1) for n in (left,right) if n)
        return "("+''.join(children)+")"
    for r in (2,4,5,17):
        whole,pairs = _root_forms("A",r)
        expected = Counter(tuple(sorted((path(a,b-a-1),path(b-a-1,r-b-1))))
                           for a,b in combinations(range(r),2))
        if pairs!=expected or whole!=Counter(path(a,r-1-a) for a in range(r)):
            raise ValueError("Incorrect marked shared path after a native deletion")
    return dict(complete_spherical_types=len(tables),rooted_native_types=len(codes),
                cyclic_triangle_and_quad_statuses=10,exact_right_angle_source_lift=True)
