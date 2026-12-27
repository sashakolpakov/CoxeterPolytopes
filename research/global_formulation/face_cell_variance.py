"""Conditional second moments of supporting ranks across measured corner classes.

For every finite or ideal endpoint set z=sum_h b[h] m_h(W). The marked
wall bank measures h*m_h(W)/55 of each corner and its regular, coarse-only
and coupon payments. Multiplying by 55/h recovers each class's first
moment of z. The all-corner second moment comes independently from native
one/two-wall deletion and partners. The class of remaining polygons uses
the total less the two small polygon populations.

For each class g choose a rational square or two roots l<=r with no
admissible integer z strictly between them. Then the one row
 Q + sum_g (l*r*M_g-(l+r)*Z_g) >= 0
is necessary by summing (z-l)(z-r) at actual corners. For squares this is
a direction of the PSD block on rank counts and disjoint class indicators.
The root-pair version also uses integrality and rank-55 packing. Costs
and first moments of fractional corner allocations are integrated with
identical nonnegative weights. No conditional second moment is posited.
"""
from bisect import bisect_left
from fractions import Fraction as F
from itertools import combinations
from . import common_face_component_cuts as face, common_face_component_moments as moments
from . import conic, marked_wall_face_payments as marked


BANK = "face_cell_variance"
SOURCE = "research/global_formulation/face_cell_variance.py"
SOURCES = tuple(sorted({*face.SOURCES,*marked.SOURCES,SOURCE}))
R = face.RANK


def _marked(slots,h,keys):
    rows = {}
    for key in keys:
        if h<=marked.hist.LOW:
            name = f"{marked.BANK}_{h}_{key}"
            if name not in slots:
                raise ValueError("Missing low marked-wall occupation "+name)
            rows[key] = {name:F(R,h)}
        else:
            special = "_loss_" in key or key=="quad_coupon"
            bank = marked.regular.BANK if special else marked.hist.BANK
            name = f"{bank}_{h}_{key}"
            if name not in slots and not special:
                raise ValueError("Missing high marked-wall occupation "+name)
            rows[key] = {name:F(1)} if name in slots else {}
    return rows


def _classes(side,roles):
    """Disjoint short-face populations, in the supplied moment units."""
    cells = {}
    for group,kind,s in (("triangle","triangles",3),("quad","quadrilaterals",4)):
        paid=roles["coarse_paid_"+group+"_"+side]
        loss=roles[group+"_loss_"+side]
        ideal=roles[group+"_ideal_corner"]
        total=(ideal if side=="ideal" else conic.plus(conic.times(s,roles[kind]),conic.times(-1,ideal)))
        cells[group+"_coarse_only"]=loss
        cells[group+"_regular"]=conic.plus(paid,conic.times(-1,loss))
        remaining=conic.plus(total,conic.times(-1,paid))
        if group=="quad" and side=="finite":
            coupon=conic.times(2,roles["quad_coupon"])
            cells["quad_coupon"]=coupon
            remaining=conic.plus(remaining,conic.times(-1,coupon))
        cells[group+"_unpaid"]=remaining
    return cells


def _layout(parent,side):
    slots=set(parent["variables"])
    raw=marked._margins(slots)
    groups=_classes(side,raw)
    by_rank={h:_classes(side,_marked(slots,h,raw)) for h in range(1,R+1)}
    return groups,by_rank


def _partition(total,short):
    return dict(short,residual=conic.plus(total,*(conic.times(-1,v) for v in short.values())))


def _native(parent,side,terms,layout):
    weights = dict(terms)
    if (not weights or len(terms)!=len(weights) or any(type(h) is not int or not 1<=h<=R or
            type(q) is not int or not q for h,q in terms)):
        raise ValueError("Invalid integral supporting-rank direction")
    labels=moments.labels()
    coeff={t:weights[t[1]] for t in labels if t[1] in weights}
    mass,first,square=moments.corner_forms(parent,side,coeff)
    short,ranks=layout
    groups=_partition(mass,short)
    linear={g:conic.plus(*(conic.times(c,ranks[h][g]) for h,c in terms)) for g in short}
    return square,groups,_partition(first,linear),face._values(labels,coeff)


def _roots(values,m,z):
    if m<0:
        raise ValueError("The source has a negative measured corner population")
    mean=(z/m if m else F(128 if z>0 else -128 if z<0 else 0))
    center=mean.limit_denominator(64)
    k=mean.numerator//mean.denominator
    opts=[(F(k),F(k+1)),(center,center)]
    j=bisect_left(values,mean)
    if 0<j<len(values):
        opts.append((F(values[j-1]),F(values[j])))
    return max(opts,key=lambda pair:((pair[0]+pair[1])*z-pair[0]*pair[1]*m,
                                      -sum(x.denominator for x in pair)))


def _penalty(square,groups,first,values,roots):
    if set(groups)!=set(roots) or set(groups)!=set(first):
        raise ValueError("Incomplete conditional populations in a variance direction")
    terms=[square]
    for g,(l,r) in roots.items():
        if l>r or any(l<v<r for v in values):
            raise ValueError("A supporting rank forest has statistic inside the proposed root interval")
        terms.extend((conic.times(l*r,groups[g]),conic.times(-(l+r),first[g])))
    return conic.plus(*terms)


def _directions(parent,side,point,layout):
    import numpy as np
    labels,G=moments.corner_matrix(parent,side,point)
    scale=np.zeros((len(labels),R))
    for j,t in enumerate(labels):
        scale[j,t[1]-1]=1
    gram=scale.T@G[1:,1:]@scale
    total=G[0,1:]@scale
    groups,ranks=layout
    classes=list(groups)
    masses=np.array([float(conic.value(groups[g],point)) for g in classes])
    first=np.array([[float(conic.value(ranks[h][g],point)) for h in range(1,R+1)] for g in classes])
    masses=np.append(masses,G[0,0]-sum(masses))
    first=np.vstack((first,total-first.sum(axis=0)))
    valid=masses>1.e-14*max(1.,abs(G[0,0]))
    means=np.zeros_like(first)
    means[valid]=first[valid]/masses[valid,None]
    covariance=gram-first[valid].T@means[valid]
    candidates={((h,1),) for h in range(1,R+1)}
    for j,k in combinations(range(1,R+1),2):
        for sign in (-1,1):
            candidates.add(((j,1),(k,sign)))
    for d in (np.ones(R),np.sqrt(np.maximum(1.e-14,np.abs(covariance.diagonal())))):
        eig,vec=np.linalg.eigh(covariance/d[:,None]/d)
        for j in range(min(R,6)):
            if eig[j]>=0:
                continue
            v=vec[:,j]/d
            order=np.argsort(-np.abs(v),kind="stable")
            v/=abs(v[order[0]])
            for size,width in ((3,4),(8,8),(16,32)):
                direction=tuple(sorted((int(k)+1,int(round(float(width*v[k])))) for k in order[:size]
                                       if round(float(width*v[k]))))
                if direction:
                    candidates.add(direction if direction[0][1]>0 else tuple((k,-q) for k,q in direction))
    ordered=sorted(candidates)
    mat=np.zeros((len(ordered),R))
    for j,b in enumerate(ordered):
        for h,c in b:
            mat[j,h-1]=c
    sums=mat@first.T
    centers=mat@means.T
    centers[:,~valid]=128*np.sign(sums[:,~valid])
    k=np.floor(centers)
    slack=np.einsum("ij,ij->i",mat@gram,mat)-np.sum((2*k+1)*sums-k*(k+1)*masses,axis=1)
    scores=slack/(1+np.einsum("ij,ij->i",mat,mat))
    if not np.all(np.isfinite(scores)):
        raise ValueError("Nonfinite conditional variance screen")
    return [ordered[j] for j in np.argsort(scores,kind="stable")[:7]],len(ordered)


def price(parent,point):
    if any(isinstance(q,float) for q in point.values()):
        raise ValueError("The conditional variance search takes only rational source coordinates")
    rows,seen,diag=[],set(),{}
    for side in ("finite","ideal"):
        layout=_layout(parent,side)
        shortlist,n=_directions(parent,side,point,layout)
        retained=0
        for direction in shortlist:
            square,groups,first,values=_native(parent,side,direction,layout)
            roots={g:_roots(values,conic.value(m,point),conic.value(first[g],point)) for g,m in groups.items()}
            row=_penalty(square,groups,first,values,roots)
            slack=conic.value(row,point)
            if slack>=0:
                continue
            digest=face._hash(face._normalize(row))
            if digest in seen:
                continue
            seen.add(digest)
            proof=dict(side=side,terms=direction,roots=roots,image=values,source_slack=slack,
                       row_sha256=face._hash(row),normalized_sha256=digest)
            rows.append((BANK+"_"+digest,row,proof))
            retained+=1
            if retained>=3:
                break
        diag[side]=dict(screened_directions=n,retained=retained,cells=[*layout[0],"residual"])
    return rows,dict(sections=diag,added_scalar_rows=len(rows),source_point_sha256=face._hash(point))


def verify(parent,point,rows):
    layouts,seen={},set()
    for name,original,proof in rows:
        side=proof["side"]
        if side not in ("finite","ideal"):
            raise ValueError("Invalid endpoint side in cell variance proof")
        if side not in layouts:
            layouts[side]=_layout(parent,side)
        terms=tuple(tuple(t) for t in proof["terms"])
        square,groups,first,values=_native(parent,side,terms,layouts[side])
        roots={g:tuple(F(q) for q in pair) for g,pair in proof["roots"].items()}
        row=_penalty(square,groups,first,values,roots)
        slack=conic.value(row,point)
        digest=face._hash(face._normalize(row))
        if (row!=original or digest in seen or slack>=0 or F(proof["source_slack"])!=slack
                or face._hash(row)!=proof["row_sha256"] or digest!=proof["normalized_sha256"]
                or tuple(proof["image"])!=values or name!=BANK+"_"+digest):
            raise ValueError("Common face-cell variance failed original-coordinate replay")
        seen.add(digest)
    return dict(original_rows_replayed=len(seen),endpoint_classes_and_integer_roots_checked=True)


def local_checks():
    # Two identical endpoint measures globally can have incompatible cell
    # first moments. Both cells have mass one. A global zero second moment
    # is consistent with the pooled zero mean; cell means +1 and -1
    # force a total square of at least two.
    groups={"triangle":{"tr":F(1)},"quad":{"qu":F(1)}}
    first={"triangle":{"zt":F(1)},"quad":{"zq":F(1)}}
    values=(-1,0,1)
    roots={g:_roots(values,1,z) for g,z in (("triangle",F(1)),("quad",F(-1)))}
    row=_penalty({"q":F(1)},groups,first,values,roots)
    point=dict(tr=1,qu=1,zt=1,zq=-1,q=0)
    if conic.value(row,point)!=-2:
        raise ValueError("Conditional variance did not separate incompatible cell assignments")
    point["q"]=2
    if conic.value(row,point):
        raise ValueError("A literal common-face cell failed its tight variance row")
    # One quad with three finite corners, one of them using a half-coupon,
    # another coarse-only and another coarse-regular. Its ideal corner is
    # coarse-only. Evaluate the very same split used by the native rows.
    roles={k:{} for k in marked._margins(set())}
    for k,v in (("quadrilaterals",1),("quad_ideal_corner",1),("coarse_paid_quad_finite",2),
                ("coarse_paid_quad_ideal",1),("quad_loss_finite",1),("quad_loss_ideal",1),
                ("quad_coupon",F(1,2))):
        roles[k]={"":F(v)}
    for side,expected in (("finite",{"quad_coupon":1,"quad_regular":1,"quad_coarse_only":1}),
                          ("ideal",{"quad_coarse_only":1})):
        got={g:conic.value(a,{}) for g,a in _classes(side,roles).items() if conic.value(a,{})}
        if got!=expected:
            raise ValueError("Regular/coarse/coupon corner classes have incorrect multiplicity")
    if _roots((-2,0,3,6),F(1),F(1))!=(0,3):
        raise ValueError("Conditional moment failed to use the hole in the achievable rank statistic")
    return dict(pooled_psd_separated_by_cell_means=True,exact_point_with_equal_second_moment=True,
                finite_and_ideal_quad_roles=True,integer_image_gap_checked=True)
