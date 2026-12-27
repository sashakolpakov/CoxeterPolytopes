"""Common integer partitions for both marked-wall and maximum-rank counts.

A supporting forest has rank W=n-2. If it has m_h components of rank h,
the face contributes h*m_h/W times each corner statistic to the marked-h
margin. Its other margin is its maximum component rank (pooled up to 19).
For every signed score on ranks the maximum over integer partitions gives
a valid projected inequality. At a triangle/quad retain four simultaneous
colors: finite paid, ideal paid, finite unpaid, ideal unpaid. The number
paid is at least k=2/1 by the inherited coarse payment theorem. With s
corners the convex hull of these four counts has six vertices: all s of
one paid color, or k of a paid color and s-k of an unpaid color. Indeed
interpolate the total paid between k and s and split each paid/unpaid
amount among its two colors. No independence of the colors is assumed.

The proposal LP shares one rank score per color over all maximum bins.
Exact knapsacks replay all integer partitions and all six color patterns,
without enumerating forests or introducing scientific coordinates.
"""
from fractions import Fraction as F
from functools import cache
from math import gcd

from . import conic, marked_wall_face_payments as marked
from . import medium_white_face_histogram as medium, shared_white_face_histogram as hist

BANK = "face_rank_partition_cuts"
SOURCE = "research/global_formulation/face_rank_partition_cuts.py"
SOURCES = tuple(sorted(set((*marked.SOURCES, SOURCE))))
WHITE = marked.WHITE
CLASSES = (0, *range(medium.LOW+1, WHITE+1))


def _query(j):
    if j==0:
        return medium.LOW, WHITE
    return min(j,WHITE-j), WHITE-j


def _bounds(q):
    """Exact max score in each class. Distinguish one largest part outside the pool."""
    @cache
    def best(k,s):
        if not s:
            return 0
        if k==1:
            return s*q[0]
        return max(best(k-1,s),q[k-1]+best(min(k,s-k),s-k))
    return [best(*_query(j))+(q[j-1] if j else 0) for j in CLASSES]


def _raw(role):
    def maximum(j):
        if not j:
            return conic.plus({f"{hist.BANK}_{hist.LOW}_{role}":F(1)},
                {f"{medium.BANK}_{i}_{role}":F(-1) for i in medium.RANKS})
        bank = medium.BANK if j<=hist.LOW else hist.BANK
        return {f"{bank}_{j}_{role}":F(1)}
    # Counts of distinguished components per unit of this face statistic.
    counts = [{f"{marked.BANK}_{h}_{role}":F(WHITE,h)} if h<=hist.LOW
              else maximum(h) for h in range(1,WHITE+1)]
    return counts,[maximum(j) for j in CLASSES]


def _mix(weights,axes):
    return [conic.plus(*(conic.times(w,a[i]) for w,a in zip(weights,axes,strict=True) if w))
            for i in range(len(axes[0]))]


def _roles():
    yield "large_faces","unit",1,1,[_raw("large_faces")],[(1,)]
    for group,face,s,k in (("triangle","triangles",3,2),("quad","quadrilaterals",4,1)):
        basic = [_raw(role) for role in (face,group+"_ideal_corner",
                 "coarse_paid_"+group+"_finite","coarse_paid_"+group+"_ideal")]
        weights = ((0,0,1,0),(0,0,0,1),(s,-1,-1,0),(0,1,0,-1))
        axes = [tuple(_mix(w,a) for a in zip(*basic,strict=True)) for w in weights]
        patterns = [(s,0,0,0),(0,s,0,0),(k,0,s-k,0),(0,k,s-k,0),(k,0,0,s-k),(0,k,0,s-k)]
        yield group,"joint",s,k,axes,patterns
        for i,label in enumerate(("finite_paid","ideal_paid","finite_unpaid","ideal_unpaid")):
            yield group,label,s,k,[axes[i]],[(1,)]
        # s times (number paid - k) for each polygon.
        w = (s-k,s-k,-k,-k)
        yield group,"payment_slack",s,k,[tuple(_mix(w,a) for a in zip(*axes,strict=True))],[(1,)]
        yield group,"unit",s,k,[basic[0]],[(1,)]


def _weighted_score(q,pattern):
    return tuple(sum(w*a for w,a in zip(pattern,col,strict=True)) for col in zip(*q,strict=True))


def _exact_maximum(q,patterns,s,k,mass):
    """Feasible color-price majorants for each max bin; choose the cheapest at this point."""
    support = [_bounds(_weighted_score(q,pat)) for pat in patterns]
    if len(q)==1:
        return support
    result = [[] for _ in q]
    for j,limits in enumerate(zip(*support,strict=True)):
        fp,ip,ff,if_,fi,ii = limits
        floor_f,floor_i = F(fp,s),F(ip,s)
        # Let delta = finite-paid minus ideal-paid potential. Tighten their
        # common shift until a pure-paid constraint is tight. The remaining
        # envelope is linear between these three breakpoints. Every choice
        # below is valid even if the supplied approximate population is unphysical.
        candidates = []
        for delta in (floor_f-floor_i,F(ff-if_,k),F(fi-ii,k)):
            b = max(floor_f-delta,floor_i)
            a = b+delta
            u = F(max(ff-k*a,if_-k*b),s-k)
            v = F(max(fi-k*a,ii-k*b),s-k)
            col = (a,b,u,v)
            if any(sum(c*x for c,x in zip(col,pat,strict=True))<rhs
                   for pat,rhs in zip(patterns,limits,strict=True)):
                raise ValueError("Invalid maximum-rank color potential")
            candidates.append((sum(c*y[j] for c,y in zip(col,mass,strict=True)),col))
        for dest,z in zip(result,min(candidates)[1],strict=True):
            dest.append(z)
    return result


def _dp_states():
    seen = set()
    def collect(k,s):
        if not s or (k,s) in seen:
            return
        seen.add((k,s))
        if k>1:
            collect(k-1,s)
            collect(min(k,s-k),s-k)
    for j in CLASSES:
        collect(*_query(j))
    return sorted(seen)


@cache
def _proposal_matrix(patterns):
    """Exact epigraph network in the numerical separator, shared across role queries."""
    from scipy.sparse import coo_matrix
    patterns = tuple(patterns)
    colors = len(patterns[0])
    nbin = len(CLASSES)
    states = _dp_states()
    first_dp = colors*(WHITE+nbin)
    offsets = {state:i for i,state in enumerate(states)}
    rows,cols,data = [],[],[]
    row_count = 0
    def row(terms):
        nonlocal row_count
        for col,value in terms:
            if value:
                rows.append(row_count); cols.append(col); data.append(value)
        row_count += 1
    for t,pattern in enumerate(patterns):
        base = first_dp+t*len(states)
        def scores(h,mult=1):
            return [(c*WHITE+h-1,x*mult) for c,x in enumerate(pattern) if x]
        def vp(k,s):
            return [(base+offsets[k,s],1)] if s else []
        for k,s in states:
            dest = [(base+offsets[k,s],-1)]
            if k==1:
                row(dest+scores(1,s))
            else:
                row(dest+vp(k-1,s))
                row(dest+scores(k)+vp(min(k,s-k),s-k))
        for i,j in enumerate(CLASSES):
            majorants = [(colors*WHITE+c*nbin+i,-x) for c,x in enumerate(pattern) if x]
            row(majorants+vp(*_query(j))+(scores(j) if j else []))
    n = first_dp+len(states)*len(patterns)
    return coo_matrix((data,(rows,cols)),shape=(row_count,n),dtype=float).tocsr(),first_dp


def _proposal(count,mass,patterns):
    import highspy as hs
    import numpy as np
    a,first_dp = _proposal_matrix(tuple(patterns))
    m,n = a.shape
    colors = len(count)
    costs = [-x for axis in count for x in axis]+[x for axis in mass for x in axis]
    scale = max(map(abs,costs),default=F(0))
    if not scale:
        return None,"zero_mass"
    lp = hs.HighsLp()
    lp.num_col_,lp.num_row_ = n,m
    lp.col_cost_ = np.array([float(x/scale) for x in costs]+[0.]*(n-first_dp))
    lim = np.full(n,float(WHITE*max(map(sum,patterns))))
    lim[:colors*WHITE] = 1.
    lp.col_lower_,lp.col_upper_ = -lim,lim
    lp.row_lower_,lp.row_upper_ = np.full(m,-hs.kHighsInf),np.zeros(m)
    lp.a_matrix_.format_ = hs.MatrixFormat.kRowwise
    lp.a_matrix_.num_col_,lp.a_matrix_.num_row_ = n,m
    lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_ = a.indptr,a.indices,a.data
    solver = hs.Highs()
    for key,val in dict(threads=1,parallel="off",output_flag=False,solver="simplex",time_limit=12.).items():
        if solver.setOptionValue(key,val)!=hs.HighsStatus.kOk:
            raise RuntimeError("HiGHS rejected a partition pricing option")
    if solver.passModel(lp)==hs.HighsStatus.kError or solver.run()==hs.HighsStatus.kError:
        return None,"numerical_error"
    sol = solver.getSolution()
    status = str(solver.getModelStatus())
    if not sol.value_valid:
        return None,status
    return [sol.col_value[c*WHITE:(c+1)*WHITE] for c in range(colors)],status


def _points(axes,point):
    return [[conic.value(r,point) for r in a] for a in axes]


def _original(q,weights,counts,margins):
    return conic.plus(*(conic.times(c,form) for scores,axis in zip(weights,margins,strict=True)
                        for c,form in zip(scores,axis,strict=True) if c),
                      *(conic.times(-c,form) for scores,axis in zip(q,counts,strict=True)
                        for c,form in zip(scores,axis,strict=True) if c))


def _quantize(raw):
    seen = set()
    for scale in (1,8,64,512,8192,65536,1048576):
        q = tuple(tuple(round(v*scale) for v in axis) for axis in raw)
        d = gcd(*(abs(z) for axis in q for z in axis))
        if not d:
            continue
        q = tuple(tuple(z//d for z in axis) for axis in q)
        if q not in seen:
            seen.add(q)
            yield q


def price(parent,point):
    if marked.BANK not in parent["metadata"]:
        raise ValueError("Requires the registered all-rank marked-wall model")
    rows,diagnostics = [],{}
    for group,mode,s,k,axes,patterns in _roles():
        tag = group+"_"+mode
        counts,margins = zip(*axes,strict=True)
        observed,mass = _points(counts,point),_points(margins,point)
        raw,status = _proposal(observed,mass,patterns)
        best = None
        for q in _quantize(raw) if raw else ():
            potentials = _exact_maximum(q,patterns,s,k,mass)
            row = _original(q,potentials,counts,margins)
            slack = conic.value(row,point)
            if slack<0:
                width = max(abs(x) for col in q for x in col)
                # Prefer the shortest separating integer directions.
                best = (BANK+"_"+tag,row,dict(group=group,mode=mode,score=q,slack=slack,width=width))
                break
        if best is not None:
            rows.append(best)
        diagnostics[tag] = dict(proposal_status=status,separated=bool(best))
    return rows,diagnostics


def verify(parent,point,rows):
    if marked.BANK not in parent["metadata"]:
        raise ValueError("Missing marked-wall parent model")
    specs = {(g,mode):(s,k,axes,pats) for g,mode,s,k,axes,pats in _roles()}
    for _,row,proof in rows:
        s,k,axes,pat = specs[proof["group"],proof["mode"]]
        counts,margins = zip(*axes,strict=True)
        q = proof["score"]
        if len(q)!=len(axes) or any(len(col)!=WHITE or any(type(c)!=int for c in col) for col in q):
            raise ValueError("Malformed integer rank scores")
        pots = _exact_maximum(q,pat,s,k,_points(margins,point))
        if (_original(q,pots,counts,margins)!=row or F(proof["slack"])>=0
                or conic.value(row,point)!=F(proof["slack"])):
            raise ValueError("Full rational partition-inequality replay failed")
    return dict(verified_rows=len(rows),all_maximum_classes=len(CLASSES),white_rank=WHITE)


def local_checks():
    # Pool includes both multisets; with max 27 fix its occurrence before
    # filling the remaining 28 units. The chosen score rewards parts 11,12.
    q = tuple(int(h in (11,12)) for h in range(1,WHITE+1))
    support = dict(zip(CLASSES,_bounds(q),strict=True))
    if support[0]!=5 or support[27]!=2 or support[44]!=1 or support[45]!=0:
        raise ValueError("Full-partition support over fixed and pooled maxima failed")
    s,k = 3,2
    axes = (q,tuple(-x for x in q),tuple(h%3-1 for h in range(1,WHITE+1)),tuple(reversed(q)))
    pats = ((3,0,0,0),(0,3,0,0),(2,0,1,0),(0,2,1,0),(2,0,0,1),(0,2,0,1))
    mass = [[1]*len(CLASSES) for _ in axes]
    majorants = _exact_maximum(axes,pats,s,k,mass)
    for part in ((11,)*5,(27,12,11,5),(55,),(21,21,13)):
        j = CLASSES.index(max(part) if max(part)>medium.LOW else 0)
        for pf in range(s+1):
            for pi in range(s+1-pf):
                if pf+pi<k:
                    continue
                for uf in range(s-pf-pi+1):
                    x = pf,pi,uf,s-pf-pi-uf
                    if sum(x[c]*(majorants[c][j]-sum(axes[c][h-1] for h in part)) for c in range(4))<0:
                        raise ValueError("A permitted mixed triangle failed the simultaneous majorant")
    return dict(white_rank=WHITE,conditional_maximum_knapsack=True,
                literal_pooled_tied_and_large_maxima=True,six_color_extreme_patterns=True)
