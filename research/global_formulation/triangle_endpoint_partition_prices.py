"""Project mixed and ideal triangle capacities onto the cusp populations.

For a physical ideal edge end let its cusp have affine factors of ranks
r adding to R=n-1. The edge end selects one node in each factor; deleting
it gives a spherical forest with component ranks s. Write h=sum min(8,s).
On a mixed edge the simplex bound gives at most sum min(8,r) incident
triangles. On an ideal--ideal edge every spherical component of the edge
is contained in one factor at both ends, so the count is at most sum h.
Mixed edges have one ideal end, ideal--ideal edges have two. Thus the
demands are 2(T1+T2) and 2T2+6T3, respectively.

The ORIGINAL native factor coordinates give the full population of (r,h)
at all ideal ends. For type T, each of its r+1 nodes is deleted on V/(r+1)
ends of a cusp with V link vertices. Take the exact deletion multiplicity
for each h and integrate with the parent's common normalization. No mixed
deletion-role coordinate occurs in any row.

Give every (r,h) a signed price z. At score weights a,b>=0, a mixed end
has leftover cost sum(a*min(8,r)-z[r,h]); the II leftover is sum(b*h-z).
For each rank, maximize over every available type/deletion h, then maximize
over every rank-R partition by Bellman recursion, obtaining c_m,c_i. This
is an exact epigraph for each leftover cost. Hence c_m times mixed edges,
c_i times II ends, and the sum of z over all native endpoints together
bound the weighted demands. An optional price on each reflected parent
rank arc is debited from the same path step, then credited from the actual
all-endpoint arc population. The path is the same reflected rank path as
in the inherited mixed-edge transport, so neither orientation is doubled.
Taking h=r instead gives a coarser bound also recorded by this search.

Scientific prices are unrestricted rationals. A floating LP proposes z
and optional arc prices; both Bellman constants are rebuilt over Q for
EVERY rank/type/deletion. If an exterior pricing point makes its support
search unbounded, bounded signed proposal coordinates still generate a
valid exact inequality. All counts are per two-face at dimension 57.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from warnings import catch_warnings, filterwarnings

from . import conic, shared_mixed_edges as mixed, triangle_edge_simplexes as edge


BANK = "triangle_endpoint_partition_prices"
SOURCES = tuple(sorted({*edge.SOURCES,"research/global_formulation/triangle_endpoint_partition_prices.py",
                        "research/global_formulation/cusp_rank_packing.py"}))
R,N = edge.R,edge.N
T = edge.T
MODES = ("rank", "deletions", "arcs")


@cache
def _histogram(t):
    hist = Counter()
    for sig,copies in edge.transport._profiles(t,True):
        h = sum(min(s,8) for _,s in sig)
        if not min(t[1],8)<=h<=t[1]:
            raise ValueError("Invalid number of available common-component triangle directions")
        hist[h] += copies
    if sum(hist.values())!=t[1]+1:
        raise ValueError("Lost an affine node in the endpoint population")
    return hist


def _layout(parent,mode):
    if mode not in MODES:
        raise ValueError("Unknown ideal endpoint price family")
    finite,ideal,sf,si=mixed._populations(parent)
    p=parent["metadata"]["cusp_rank_packing"]
    if p["total_factor_rank"]!=R or F(p["shared_mass_scale"])!=si:
        raise ValueError("Cusp rank path scale differs from original factor units")
    endpoints=defaultdict(dict)
    for t,slot in ideal.items():
        r=t[1]
        for h,copies in _histogram(t).items():
            cell = r,(r if mode=="rank" else h)
            row=endpoints[cell]
            row[slot]=row.get(slot,F(0))+si*copies/F(N*(r+1))
    if {r for r,_ in endpoints}!=set(range(1,R+1)):
        raise ValueError("A rank is missing from the complete endpoint occupation")
    arcs={}
    if mode=="arcs":
        for rec in p["arcs"]:
            start,r=rec["start"],rec["rank"]
            if rec["reflected_start"]!=R-start-r or start>R-start-r:
                raise ValueError("Invalid original reflected arc")
            arcs[start,r]={rec["variable"]:si/N}
        if set(arcs)!={(j,r) for j,r,_ in edge.transport._ideal_orbits()}:
            raise ValueError("Incomplete reflected parent rank graph")
    mixed_form={edge.transport.MASS:F(1)}
    finite_ends={slot:sf*t[1]/N**3 for t,slot in finite.items()}
    end_forms={
        "physical":conic.plus({"count_f1":F(2)},conic.times(-1,finite_ends),conic.times(-1,mixed_form)),
        "cusp":conic.plus({p["parent_mass_slot"]:si/N**2},conic.times(-1,mixed_form))}
    return endpoints,arcs,mixed_form,end_forms


def _bellman(z,gamma,a,b):
    by_rank=defaultdict(list)
    for (r,h),price in z.items():
        by_rank[r].append((a*min(8,r)-price,b*h-price))
    costs=[None]+[tuple(max(x[k] for x in by_rank[r]) for k in (0,1)) for r in range(1,R+1)]
    bounds=[[F(0)],[F(0)]]
    for end in range(1,R+1):
        for k in (0,1):
            bounds[k].append(max(bounds[k][end-r]+costs[r][k]-gamma.get((min(end-r,R-end),r),0)
                                 for r in range(1,end+1)))
    return tuple(v[-1] for v in bounds)


def _row(layout,z,gamma,a,b,ending):
    cells,arcs,mixed_form,end_forms=layout
    if min(a,b)<0 or not a+b or set(cells)!=set(z) or not gamma.keys()<=arcs.keys():
        raise ValueError("Invalid endpoint prices or an incomplete exact type domain")
    cm,ci=_bellman(z,gamma,a,b)
    terms=[conic.times(cm,mixed_form),conic.times(ci,end_forms[ending]),
           {T[1]:-2*a,T[2]:-2*(a+b),T[3]:-6*b}]
    terms.extend(conic.times(price,cells[cell]) for cell,price in z.items() if price)
    terms.extend(conic.times(price,arcs[arc]) for arc,price in gamma.items() if price)
    return conic.plus(*terms),cm,ci


def row(parent, proof):
    """Reconstruct the original-coordinate cut from sparse exact scientific prices."""
    layout=_layout(parent,proof["mode"])
    z={cell:F(0) for cell in layout[0]}
    for r,h,price in proof["factor_prices"]:
        if (r,h) not in z:
            raise ValueError("Price for an absent rank/deletion class")
        z[r,h]=F(price)
    gamma={(q,r):F(x) for q,r,x in proof["arc_prices"]}
    a,b=map(F,proof["score_weights"])
    form,cm,ci=_row(layout,z,gamma,a,b,proof["ii_endpoint_mass"])
    if (cm,ci)!=(F(proof["mixed_residual"]),F(proof["ii_residual"])):
        raise ValueError("The proposed endpoint upper constants failed exact Bellman replay")
    return form


@cache
def _epigraph(cells,arcs):
    from scipy.sparse import coo_matrix
    z={c:i for i,c in enumerate(cells)}
    g={c:i+len(z) for i,c in enumerate(arcs)}
    n=len(z)+len(g)
    u=[[None]+[n+k*R+i for i in range(R)] for k in (0,1)]
    p=[[None]+[n+(k+2)*R+i for i in range(R)] for k in (0,1)]
    n+=4*R
    rows,cols,values,rhs=[],[],[],[]
    def add(items,wa=0,wb=0):
        idx=len(rhs)
        for x,c in items:
            if x is not None:
                rows.append(idx); cols.append(x); values.append(c)
        rhs.append((wa,wb))
    for (r,h),i in z.items():
        add([(i,-1),(u[0][r],-1)],-min(r,8),0)
        add([(i,-1),(u[1][r],-1)],0,-h)
    for end in range(1,R+1):
        for r in range(1,end+1):
            arc=g.get((min(end-r,R-end),r))
            for k in (0,1):
                add([(p[k][end-r],1),(u[k][r],1),(p[k][end],-1),(arc,-1)])
    mat=coo_matrix((values,(rows,cols)),shape=(len(rhs),n)).tocsr()
    return z,g,p,mat,rhs


def _propose(layout,point,a,b,ending):
    import numpy as np
    from scipy.optimize import linprog
    cells,arcs,mixed_form,end_forms=layout
    zi,gi,pi,mat,weighted=_epigraph(tuple(sorted(cells)),tuple(sorted(arcs)))
    objective=np.zeros(mat.shape[1])
    for c,i in zi.items():
        objective[i]=float(conic.value(cells[c],point))
    for c,i in gi.items():
        objective[i]=float(conic.value(arcs[c],point))
    objective[pi[0][-1]]=float(conic.value(mixed_form,point))
    objective[pi[1][-1]]=float(conic.value(end_forms[ending],point))
    rhs=[float(a*u+b*v) for u,v in weighted]
    with catch_warnings():
        filterwarnings("ignore",message="Unrecognized options detected.*",category=Warning)
        for limit in (None,4*R*R*max(a,b)):
            bounds=(None,None) if limit is None else (-float(limit),float(limit))
            proposal=linprog(objective,A_ub=mat,b_ub=rhs,bounds=bounds,method="highs-ds",
                             options={"threads":1})
            if proposal.success:
                break
    if not proposal.success:
        raise ValueError("Both ideal-endpoint price proposals failed: "+proposal.message)
    prices=[F(float(v)).limit_denominator(4096) for v in proposal.x]
    return {key:prices[i] for key,i in zi.items()},{key:prices[i] for key,i in gi.items() if prices[i]},limit


def row_candidates(parent,point):
    """Propose on the point; each returned inequality is repriced over all states."""
    out=[]
    layouts={mode:_layout(parent,mode) for mode in MODES}
    for mode,scores in (("rank",((1,0),)),("deletions",((0,1),(1,1),(2,1),(1,2),(4,1),(1,4))),
                        ("arcs",((1,0),(1,1),(2,1),(1,2)))):
        layout=layouts[mode]
        end_forms=layout[3]
        # The physical and aggregate-cusp expressions agree for every actual
        # chamber, while a partial source can supply either native marginal.
        endings=("physical","cusp")
        equal_at_source=conic.value(end_forms["physical"],point)==conic.value(end_forms["cusp"],point)
        for a,b in scores:
            prices=None
            for ending in endings:
                if prices is None or not equal_at_source:
                    prices=_propose(layout,point,a,b,ending)
                z,gamma,limit=prices
                form,cm,ci=_row(layout,z,gamma,a,b,ending)
                proof=dict(mode=mode,ii_endpoint_mass=ending,score_weights=[a,b],mixed_residual=cm,
                           ii_residual=ci,factor_prices=[(r,h,v) for (r,h),v in sorted(z.items()) if v],
                           arc_prices=[(q,r,v) for (q,r),v in sorted(gamma.items())],
                           proposal_bound=limit,source_slack=conic.value(form,point))
                out.append((f"{BANK}_{mode}_{a}_{b}_{ending}",form,proof))
    return out


def local_checks():
    source=edge.local_checks()
    for t in (("A",3),("B",4),("C",9),("D",12),("E",7),("F",4),("G",2)):
        hist=_histogram(t)
        if sum(hist.values())!=t[1]+1 or sum(v*c for v,c in hist.items())>t[1]*(t[1]+1):
            raise ValueError("Native affine deletion scores exceed the edge rank")
    # Two distinct complete rank partitions attain their own side of this
    # joint epigraph, independently of the type assigned at every step.
    z={(r,r):F(min(8,r)) for r in range(1,R+1)}
    if _bellman(z,{},F(1),F(1))!=(F(0),F(R-8)):
        raise ValueError("Native mixed/ideal rank Bellman costing error")
    # Symmetric orbit price depending on rank is equivalent to moving the
    # same signed amount into its factor potential.
    g={(s,r):F(r-9,5) for s,r,_ in edge.transport._ideal_orbits()}
    moved={cell:p+F(cell[0]-9,5) for cell,p in z.items()}
    if _bellman(z,g,F(3),F(2))!=_bellman(moved,{},F(3),F(2)):
        raise ValueError("Incorrect reflected-orbit endpoint multiplicity")
    return dict(affine_deletion_examples=7,checked_rank_target=R,all_end_roles_integrated=True,
                reflected_price_transfer_verified=True,underlying_triangle_caps=source)
