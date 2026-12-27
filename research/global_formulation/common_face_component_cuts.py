"""Common supporting-component statistics at finite and ideal face corners.

Let t=b.m(W) be integral on the spherical rank-55 forest W supporting a
two-face. All its corners have the same t. Assign a color the cost
w (t+c)(t+c-e), where e=0 or 1, w>=0 and c is integral. For f finite
and i ideal corners the total is at least min_t (f cost_F+i cost_I).
The minimum ranges over every possible t for rank-55 spherical forests.
Triangle and quadrilateral status counts give these color populations.
For larger polygons subtract each color's minimum cost. Each mixed side
uses two endpoints and each corner belongs to at most two mixed sides.
The residual cost is at least half its mixed-side count times the minimum
combined residual endpoint costs. Complete native first and partner
moments price both cost totals by the common two-wall deletion census.

Floating Gram matrices propose directions only. Full original-coordinate
coefficients, the image of t and the slack of each accepted row are exact.
"""
from fractions import Fraction as F
from itertools import combinations, product
from . import common_face_component_moments as moments, conic, polygon_vertex_status as status

BANK = "common_face_component_cuts"
SOURCE = "research/global_formulation/common_face_component_cuts.py"
SOURCES = tuple(sorted(set((*moments.SOURCES,*status.SOURCES,SOURCE))))
RANK = moments.N-2
WEIGHTS = ((1,1),(2,1),(1,2),(4,1),(1,4),(1,0),(0,1))
SHAPES = tuple(product((0,1),repeat=2))
LIMIT = 6


def _colors():
    return [(status._class_name(group,i,m),size-i,i)
            for group,size,states in (("triangle",3,status.TRIS),("quad",4,status.QUADS))
            for i,m in states]


def _values(labels, coefficients, rank=RANK):
    """Image of the complete rank-constrained multiset, with repetition."""
    options = sorted({(t[1],coefficients.get(t,0)) for t in labels if t[1]<=rank})
    images = [{0}]+[set() for _ in range(rank)]
    for n in range(1,rank+1):
        for r,a in options:
            if r>n:
                break
            images[n].update(z+a for z in images[n-r])
    if not images[rank]:
        raise ValueError("Empty image of the spherical rank schema")
    return tuple(sorted(images[rank]))


def _quad(x,gap):
    return x*(x-gap)


def _floor_row(params, values):
    wf,wi,ef,ei,cf,ci = params
    finite = [wf*_quad(v+cf,ef) for v in values]
    ideal = [wi*_quad(v+ci,ei) for v in values]
    fm,im = min(finite),min(ideal)
    row = {name:F(min(f*a+i*b for a,b in zip(finite,ideal,strict=True))) for name,f,i in _colors()}
    row.update(large_faces=F(5*fm),extra_sides=F(fm),residual_ideal_corner=F(im-fm))
    row[status.RESIDUAL] = F(min(a+b for a,b in zip(finite,ideal,strict=True))-fm-im,2)
    return {k:v for k,v in row.items() if v}


def _row(params,forms,values):
    wf,wi,ef,ei,cf,ci = params
    if (min(wf,wi)<0 or wf+wi==0 or ef not in (0,1) or ei not in (0,1)
            or any(type(v) is not int for v in params)):
        raise ValueError("Invalid integer common-face penalty")
    parts = [conic.times(-1,_floor_row(params,values))]
    for (mass,linear,square),w,e,c in zip(forms,(wf,wi),(ef,ei),(cf,ci),strict=True):
        parts.extend((conic.times(w,square),conic.times(w*(2*c-e),linear),conic.times(w*c*(c-e),mass)))
    return conic.plus(*parts)


def _probes(labels,finite,ideal):
    """Singles, signed pairs, and sparse rounded covariance directions."""
    import numpy as np
    used = np.flatnonzero(np.any(finite[1:]!=0,axis=1)|np.any(ideal[1:]!=0,axis=1))
    directions = {((int(i),1),) for i in used}
    for i,j in combinations(used,2):
        for s in (-1,1):
            directions.add(((int(i),1),(int(j),s)))
    for a,b in WEIGHTS:
        g = a*finite+b*ideal
        m = g[0,0]
        centered = g[1:,1:]-(np.outer(g[0,1:],g[0,1:])/m if m>0 else 0)
        eigen,vec = np.linalg.eigh(centered)
        candidates = [vec[:,k] for k in range(min(4,len(eigen))) if eigen[k]<0]
        if finite[0,0]>0 and ideal[0,0]>0:
            delta = finite[0,1:]/finite[0,0]-ideal[0,1:]/ideal[0,0]
            candidates.append(delta)
            scale = max(1.e-12,float(np.max(np.abs(eigen))))
            candidates.append(vec@((vec.T@delta)/np.maximum(np.abs(eigen),scale*1.e-7)))
        for v in candidates:
            order = np.argsort(-np.abs(v),kind="stable")
            norm = abs(v[order[0]])
            if not norm:
                continue
            for count,width in ((3,4),(6,8),(12,16)):
                d = tuple(sorted((int(i),int(round(float(width*v[i]/norm)))) for i in order[:count]
                                 if round(float(width*v[i]/norm))))
                if d:
                    directions.add(d if d[0][1]>0 else tuple((i,-c) for i,c in d))
    return sorted(directions)


def _float_floor(params,lower,upper,counts):
    """Fast screen using the interval enclosing each integral statistic."""
    import numpy as np
    wf,wi,ef,ei,cf,ci = params
    def cost(f,i):
        a,b = wf*f,wi*i
        if not a+b:
            return 0
        z0 = (a*(ef-2*cf)+b*(ei-2*ci))//(2*(a+b))
        def at(z):
            z = np.clip(z,lower,upper)
            return a*_quad(z+cf,ef)+b*_quad(z+ci,ei)
        return np.minimum(at(z0),at(z0+1))
    fm,im = cost(1,0),cost(0,1)
    known = sum(n*cost(f,i) for f,i,n in counts["classes"])
    return (known+counts["rf"]*fm+counts["ri"]*im
            +0.5*counts["mixed"]*(cost(1,1)-fm-im))


def _shortlist(labels,finite,ideal,point):
    import numpy as np
    dirs = _probes(labels,finite,ideal)
    if not dirs:
        return [],0
    sqnorm = np.array([sum(c*c for _,c in b) for b in dirs])
    bound = np.array([[sum(min(0,c)*(RANK//labels[j][1]) for j,c in b),
                       sum(max(0,c)*(RANK//labels[j][1]) for j,c in b)] for b in dirs])
    for k,b in enumerate(dirs):
        if all(c==1 for _,c in b):
            bound[k,1]=RANK//min(labels[j][1] for j,c in b)
    def moments_at(gram):
        means = np.array([sum(c*gram[0,i+1] for i,c in b) for b in dirs])
        squares = np.array([sum(c*c*gram[i+1,i+1] for i,c in b)
            +2*sum(u*v*gram[i+1,j+1] for (i,u),(j,v) in combinations(b,2)) for b in dirs])
        return gram[0,0],means,squares
    f,fl,fq = moments_at(finite)
    i,il,iq = moments_at(ideal)
    ri = float(point["residual_ideal_corner"])
    counts = dict(classes=[(x,y,float(point[name])) for name,x,y in _colors() if point[name]],
                  rf=float(5*point["large_faces"]+point["extra_sides"])-ri,ri=ri,
                  mixed=float(point[status.RESIDUAL]))
    pool = {}
    for a,b in WEIGHTS:
        k = sum(n*(a*x*b*y)/(a*x+b*y) for x,y,n in counts["classes"] if a*x+b*y)
        k += counts["mixed"]*a*b/(2*(a+b))
        h = np.array([[a*f-k,k],[k,b*i-k]])
        optimum = -np.linalg.pinv(h,rcond=1.e-9)@np.array([a*fl,b*il])
        own = np.stack((-fl/f if f>0 else np.zeros_like(fl),-il/i if i>0 else np.zeros_like(il)))
        for ef,ei in SHAPES:
            if (not a and ef) or (not b and ei):
                continue
            for real in (optimum,own):
                shifts = np.floor(np.clip(real+np.array([[ef/2],[ei/2]]),-512,512)).astype(np.int64)
                for df,di in ((0,0),(0,1),(1,0),(1,1)):
                    cf = shifts[0]+df if a else np.zeros(len(dirs),dtype=np.int64)
                    ci = shifts[1]+di if b else np.zeros(len(dirs),dtype=np.int64)
                    slack = (a*(fq+(2*cf-ef)*fl+_quad(cf,ef)*f)
                             +b*(iq+(2*ci-ei)*il+_quad(ci,ei)*i)
                             -_float_floor((a,b,ef,ei,cf,ci),bound[:,0],bound[:,1],counts))
                    score = slack/((a+b)*(sqnorm+1)+a*cf*cf+b*ci*ci)
                    if not np.all(np.isfinite(score)):
                        raise ValueError("Nonfinite common-face diagnostic")
                    for j in np.argsort(score,kind="stable")[:4]:
                        params = (a,b,ef,ei,int(cf[j]),int(ci[j]))
                        pool[dirs[j],params] = float(score[j])
    def group(key):
        _,(a,b,ef,ei,cf,ci) = key
        return ("finite" if not b else "ideal" if not a else
                "different" if (cf,ef)!=(ci,ei) else "same")
    ordered = sorted(pool,key=lambda k:(pool[k],len(k[0]),k))
    classified = [next((k for k in ordered if group(k)==kind),None)
                  for kind in ("different","finite","ideal","same")]
    return list(dict.fromkeys([*(k for k in classified if k is not None),*ordered])),len(dirs)


def _forms(parent,labels,terms):
    if (not terms or len({(k,h) for k,h,_ in terms})!=len(terms)
            or any(type(c) is not int or not c for _,_,c in terms)):
        raise ValueError("Malformed integral common-face direction")
    coeff = {(f,r):c for f,r,c in terms}
    return tuple(moments.corner_forms(parent,side,coeff) for side in ("finite","ideal")),_values(labels,coeff)


def _hash(form):
    return conic.digest_bytes(conic.canonical(form))


def _normalize(row):
    return conic.times(F(1)/max(abs(c) for c in row.values()),row)


def price(parent,point):
    if any(isinstance(q,float) for q in point.values()):
        raise ValueError("Common-face pricing requires rational source coordinates")
    labels,fg = moments.corner_matrix(parent,"finite",point)
    ids,ig = moments.corner_matrix(parent,"ideal",point,labels=labels)
    if ids!=labels or labels!=moments.labels():
        raise ValueError("The endpoints use different spherical catalogues")
    shortlist,proposals = _shortlist(labels,fg,ig,point)
    cache,rows,seen = {},[],set()
    exact_attempts=0
    for direction,params in shortlist:
        terms = tuple((labels[j][0],labels[j][1],c) for j,c in direction)
        if terms not in cache and len(cache)>=8:
            continue
        if terms not in cache:
            cache[terms] = _forms(parent,labels,terms)
        native,values = cache[terms]
        row = _row(params,native,values)
        exact_attempts+=1
        slack = conic.value(row,point)
        if slack<0:
            digest = _hash(_normalize(row))
            if digest not in seen:
                seen.add(digest)
                proof=dict(terms=terms,params=params,source_slack=slack,image=values,
                           normalized_sha256=digest,row_sha256=_hash(row))
                rows.append((BANK+"_"+digest,row,proof))
                if len(rows)>=LIMIT:
                    break
        if exact_attempts>=28:
            break
    diagnostics = dict(priced_directions=proposals,exact_tested=exact_attempts,
                       exact_directions=len(cache),complete_spherical_types=len(labels),
                       source_point_sha256=_hash(point),added_scalar_rows=len(rows))
    return rows,diagnostics


def verify(parent,point,rows):
    labels=moments.labels()
    cache,seen = {},set()
    for name,original,proof in rows:
        terms=tuple(tuple(t) for t in proof["terms"])
        if terms not in cache:
            cache[terms] = _forms(parent,labels,terms)
        forms,values = cache[terms]
        row = _row(tuple(proof["params"]),forms,values)
        slack = conic.value(row,point)
        digest = _hash(_normalize(row))
        if (tuple(proof["image"])!=values or slack!=F(proof["source_slack"]) or slack>=0
                or row!=original or _hash(row)!=proof["row_sha256"] or digest!=proof["normalized_sha256"]
                or digest in seen or name!=BANK+"_"+digest):
            raise ValueError("Original-coordinate common-face pricing failed replay")
        seen.add(digest)
    return dict(original_slacks_replayed=len(seen),complete_value_image_checked=True)


def extend(parent,point):
    if BANK in parent["metadata"]:
        raise ValueError("Common-face penalty family already present")
    rows,diagnostics=price(parent,point)
    details=dict(diagnostics=diagnostics,rows=[dict(name=name,**proof) for name,_,proof in rows],
                 added_scalar_rows=len(rows),added_variables=0,added_equalities=0,
                 status="EXACT_COMMON_FACE_SEPARATION" if rows else "NO_COMMON_FACE_SEPARATION_FOUND")
    if not rows:
        return parent,details
    blocks=[dict(name=name,entries=[[row]]) for name,row,_ in rows]
    return conic.model(parent["variables"],[*parent["blocks"],*blocks],parent["equations"],
                       dict(parent["metadata"],**{BANK:details})),details


def verify_pricing(parent,point,details):
    if details["diagnostics"]["source_point_sha256"]!=_hash(point) or len(details["rows"])!=details["added_scalar_rows"]:
        raise ValueError("Different source point or number of common-face rows")
    rows=[]
    for proof in details["rows"]:
        params=tuple(proof["params"])
        terms=tuple(tuple(t) for t in proof["terms"])
        forms,values=_forms(parent,moments.labels(),terms)
        rows.append((proof["name"],_row(params,forms,values),proof))
    return verify(parent,point,rows)


def local_checks():
    labels = (("A",1),("A",2),("D",4))
    values = _values(labels,{("A",2):3,("D",4):-2},5)
    if values!=(-2,0,3,6):
        raise ValueError("Rank packing lost repeated, missing or negative statistic values")
    colors = {k for k,_,_ in _colors()}
    penalty_cases = ((1,1,0,0,0,-1),(1,2,1,0,2,-2),(3,1,0,1,-4,0))
    for params in penalty_cases:
        row = _floor_row(params,values)
        wf,wi,ef,ei,cf,ci = params
        for size in range(3,9):
            for word in product((0,1),repeat=size):
                i,mixed = status._status(word)
                f=size-i
                if size<=4:
                    name=status._class_name("triangle" if size==3 else "quad",i,mixed)
                    if name not in colors:
                        raise ValueError("Unregistered polygon status")
                    bound=row.get(name,0)
                else:
                    bound=(row.get("large_faces",0)+row.get("extra_sides",0)*(size-5)
                           +row.get("residual_ideal_corner",0)*i+row.get(status.RESIDUAL,0)*mixed)
                costs=[f*wf*_quad(z+cf,ef)+i*wi*_quad(z+ci,ei) for z in values]
                if bound>min(costs) or (size<=4 and bound!=min(costs)):
                    raise ValueError("Common-face status bound failed its literal walk")
    tag=status._class_name("triangle",1,2)
    if _floor_row(penalty_cases[0],(0,1))[tag]!=1:
        raise ValueError("Independent endpoint choices failed the common-support fixture")
    return dict(native=moments.local_checks(),rank_image_with_holes=list(values),
                binary_words_through_length_eight=True,mixed_corners_share_one_integer=True)
