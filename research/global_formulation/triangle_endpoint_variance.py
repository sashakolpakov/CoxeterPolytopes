"""Two endpoint classes must share the native second moment of triangle capacity.

At a cusp edge end set A=sum_i min(8,r_i) and B=sum_i h_i, with
h_i=sum_s min(8,s) over the surviving components in the deletion of the
ith affine factor. Write M,I for the mixed-end and ideal--ideal-end masses
and X,Y for 2(T1+T2), 2T2+6T3. For integers a,b>=0 take D=aA-bB.
The simplex capacities imply aX+bY <= b*integral(B)+integral_mixed(D).
Thus L=aX+bY-b*integral(B) lower-bounds the latter mixed integral.

The V edge ends at a cusp run through the full Cartesian product of
its factor-node deletions. Conditional on the native forest their
deletions are independent and uniform. For a factor type t of rank r
let d_t=a*min(8,r)-b*mean(h_t). Then the conditional second moment of
D equals (sum d_t)^2 plus sum b^2*Var(h_t). With R=sum r the identity

 (sum d_t)^2 = R sum d_t^2/r
               -sum_{i<j} r_i r_j (d_i/r_i-d_j/r_j)^2

expresses the first term using the parent's exact ideal factorial
partner moments. Repeated copies of one type contribute zero to the
last sum. Its coefficients are nonpositive, so dropping any selected
pair penalties gives an upper bound on the second moment, over every
actual cusp and independently of the pricing point. We emit a sparse
version retaining all nonzero source penalties as well as the full one.

For each of the two endpoint populations choose two equal rational
roots or two consecutive integers; an integer D has nonnegative product
(D-l)(D-u). Let t_M=l_M+u_M, p_M=l_M*u_M and similarly for I. Whenever
t_M>t_I, integration gives a necessary original-coordinate inequality:

 integral(D^2)-t_I*integral(D)+p_M*M+p_I*I-(t_M-t_I)*L >= 0.

This incorporates both the endpoint score and the measured integer
partition variance. The rank-uniform derivation is instantiated at 57.
"""
from fractions import Fraction as F
from itertools import combinations, product

from . import common_face_component_moments as native, conic, marked_wall_partners as partners
from . import triangle_endpoint_partition_prices as partition


BANK="triangle_endpoint_variance"
SOURCES=tuple(sorted({*partition.SOURCES,*native.SOURCES,
    "research/global_formulation/common_face_component_moments.py",
    "research/global_formulation/triangle_endpoint_variance.py"}))
N,R,T=partition.N,partition.R,partition.T
SCORES=((1,0),(0,1),(1,1),(2,1),(1,2),(4,1),(1,4))


def _layout(parent):
    pop,unit,rank,seconds=native._layout(parent,"ideal")
    if rank!=R:
        raise ValueError("Unexpected physical ideal-end rank")
    rows=[]
    names=set(parent["variables"])
    for t,v,slot,raw in native._pairs("ideal",pop,rank,seconds):
        if t!=v:
            if slot not in names:
                raise ValueError("A factor partner occupation is missing")
            rows.append((t,v,slot,unit*N if raw else F(1)))
    _,_,m,ends=partition._layout(parent,"rank")
    return pop,unit,rows,m,ends


def _forms(layout,a,b):
    if type(a) is not int or type(b) is not int or min(a,b)<0 or a+b==0:
        raise ValueError("Nonzero integral capacity scores are required")
    pop,unit,pairs,_,_=layout
    br,first,square,penalties={},{},{},{}
    means={}
    for t,slot in pop.items():
        r=t[1]
        hist=partition._histogram(t)
        h=F(sum(v*k for v,k in hist.items()),r+1)
        h2=F(sum(v*v*k for v,k in hist.items()),r+1)
        mu=a*min(8,r)-b*h
        means[t]=mu/r
        partners._add(br,slot,unit*h)
        partners._add(first,slot,unit*mu)
        partners._add(square,slot,unit*(R*mu*mu/r+b*b*(h2-h*h)))
    for t,v,slot,scale in pairs:
        value=scale*t[1]*v[1]*(means[t]-means[v])**2
        if value:
            partners._add(penalties,slot,-value)
    demand=conic.plus({T[1]:2*a,T[2]:2*(a+b),T[3]:6*b},conic.times(-b,br))
    return first,square,penalties,demand


def _check_roots(pair):
    l,u=map(F,pair)
    if l!=u and (u!=l+1 or l.denominator!=1):
        raise ValueError("Endpoint score roots must be equal or consecutive integers")
    return l+u,l*u


def _replay(first,square,penalties,demand,mass,ii,roots):
    tm,pm=_check_roots(roots[0])
    ti,pi=_check_roots(roots[1])
    if tm<=ti:
        raise ValueError("Two-state slope must preserve the mixed-endpoint demand direction")
    return conic.plus(square,penalties,conic.times(-ti,first),conic.times(pm,mass),
                      conic.times(pi,ii),conic.times(ti-tm,demand))


def row(parent,proof):
    a,b=proof["score_weights"]
    layout=_layout(parent)
    first,square,penalties,demand=_forms(layout,a,b)
    selected=proof["retained_penalties"]
    if selected is not None:
        if len(set(selected))!=len(selected) or not set(selected)<=set(penalties):
            raise ValueError("Unknown or repeated retained partner coordinate")
        penalties={k:penalties[k] for k in selected}
    return _replay(first,square,penalties,demand,layout[3],layout[4][proof["ii_endpoint_mass"]],
                   proof["roots"])


def _choices(x):
    k=x.numerator//x.denominator
    return {(F(k),F(k+1)),*((y,y) for y in (F(round(x)),x.limit_denominator(8),x.limit_denominator(32)))}


def _price(m,i,total,lower,second,a,b):
    # For genuine masses the separated-square optimum has its two
    # centers at lower/m and (total-lower)/i when these are ordered.
    m,i,total,lower,second=map(F,(m,i,total,lower,second))
    radius=F(2*R*(a+b)+1)
    clip=lambda v:max(-radius,min(radius,v))
    xm=clip(lower/m) if m>0 else (radius if lower>0 else F(0))
    xi=clip((total-lower)/i) if i>0 else (-radius if lower>total else F(0))
    # At an exterior point or reversed conditional means a unit-spacing
    # comparison remains meaningful and never changes row validity.
    common=clip(total/(m+i)) if m+i>0 else F(0)
    upper=_choices(xm)|_choices(common+1)
    down=_choices(xi)|_choices(common-1)
    best=None
    for mr,ir in product(sorted(upper),sorted(down)):
        tm,pm=_check_roots(mr)
        ti,pi=_check_roots(ir)
        if tm<=ti:
            continue
        value=second-ti*total+pm*m+pi*i-(tm-ti)*lower
        # Compare in units of the same required lower-bound statistic.
        score=value/(tm-ti)
        candidate=(score,mr,ir,value)
        if best is None or candidate<best:
            best=candidate
    if best is None:
        raise ValueError("Missing ordered rational endpoint prices")
    return best[1:3],best[3]


def row_candidates(parent,point):
    layout=_layout(parent)
    out=[]
    for a,b in SCORES:
        first,square,penalties,demand=_forms(layout,a,b)
        # Every omitted pair is an identifiable nonnegative native
        # population, including the raw cross moments used by the parent.
        keep={v:c for v,c in penalties.items() if point[v]}
        second=conic.value(square,point)+conic.value(keep,point)
        linear=conic.value(first,point)
        lower=conic.value(demand,point)
        m=conic.value(layout[3],point)
        for ending,ii in layout[4].items():
            roots,computed=_price(m,conic.value(ii,point),linear,lower,second,a,b)
            variants=[("full",penalties,None)]
            if len(keep)<len(penalties):
                variants.append(("sparse",keep,sorted(keep)))
            for tag,pens,selected in variants:
                form=_replay(first,square,pens,demand,layout[3],ii,roots)
                slack=conic.value(form,point)
                if slack!=computed:
                    raise ValueError("Endpoint variance differs from the original point evaluation")
                proof=dict(score_weights=[a,b],roots=roots,ii_endpoint_mass=ending,
                           retained_penalties=selected,available_penalty_count=len(penalties),
                           source_slack=slack)
                out.append((f"{BANK}_{a}_{b}_{ending}_{tag}",form,proof))
    return out


def local_checks():
    # Same-type copies have independent deletion choices. Compare literal
    # endpoint sums on product links against the within- and between-factor
    # formula; the two-repeat fixture also tests the zero diagonal penalty.
    for ranks,hvals in (((4,4),((2,4),(2,4))),((2,3,5),((2,1),(3,3,1),(5,2))),
                        ((1,6),((1,),(3,4,6,2)))):
        for a,b in ((1,0),(1,2),(3,1)):
            all_values=[sum(a*min(8,r)-b*h for r,h in zip(ranks,hs)) for hs in product(*hvals)]
            means=[F(sum(a*min(r,8)-b*x for x in xs),len(xs)) for r,xs in zip(ranks,hvals)]
            variances=[F(sum((a*min(r,8)-b*x-v)**2 for x in xs),len(xs))
                       for r,xs,v in zip(ranks,hvals,means)]
            square=sum(ranks)*sum(v*v/r for r,v in zip(ranks,means))+sum(variances)
            for i,j in combinations(range(len(ranks)),2):
                square-=ranks[i]*ranks[j]*(means[i]/ranks[i]-means[j]/ranks[j])**2
            if square!=F(sum(d*d for d in all_values),len(all_values)):
                raise ValueError("Cartesian endpoint second moment failed exact expectation check")
            # Split the two classes by an arbitrary physical endpoint mark.
            for j in (0,1,len(all_values)//2,len(all_values)):
                lo=sum(all_values[:j])
                total=sum(all_values)
                _,slack=_price(j,len(all_values)-j,total,lo,sum(d*d for d in all_values),a,b)
                if slack<0:
                    raise ValueError("Two-state integer-square bound failed at an actual marked subset")
    return dict(product_link_fixtures=3,integral_score_directions_checked=3,
                mixed_only_and_repeated_factors_checked=True,nonpositive_cross_penalties=True)
