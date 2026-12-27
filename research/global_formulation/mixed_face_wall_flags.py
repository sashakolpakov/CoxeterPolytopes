"""Match mixed edge incidences and polygon vertex statuses at each marked wall rank.

A finite--ideal edge has a spherical diagram E of rank R=n-1. Its incident
two-faces have support E-a, one for each node a. Each component U in E
contributes (R-r)*[r=h] plus the count of rank-h components among all U-a
to the sum of m_h(E-a). Multiplication by h/(n-2) gives the geometric wall
share. Typed populations of components in mixed edge diagrams are already
literal finite-side (or ideal-side) marginals of the transport model.

The same wall share weights polygon colors, mixed sides and coarse paid
corners. Include every binary triangle/quad status and all paid counts
compatible with its colors and coarse payment lower bound. For polygons of
size at least five, (faces, excess sides above five, ideal corners, mixed
sides) is in the cone of the pentagon and hexagon statuses and three rays.
A repeated cyclic color can be removed without changing the number of mixed
sides. A longer alternating cycle can be shortened by removing consecutive
opposite colors, losing two mixed sides. This proves the lift at arbitrary
size. The rays are also limits of pure and alternating long polygons.

Price the shared nonnegative occupation cone in its row dual. A short
integer rounding is repaired against *every* column before original-row
replay. No numerical infeasibility assertion is used.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd

from . import conic, edge_completion_pricing as edge, face_rank_partition_cuts as ranks
from . import marked_wall_face_payments as marked, mixed_edge_forest_transport as transport
from . import polygon_vertex_status as status

BANK = "mixed_face_wall_flags"
SOURCE = "research/global_formulation/mixed_face_wall_flags.py"
SOURCES = tuple(sorted(set((*ranks.SOURCES,*transport.SOURCES,*edge.SOURCES,SOURCE))))
R,WHITE = transport.R,ranks.WHITE


@cache
def _local_hist(t):
    r = t[1]
    counts = Counter({r:R-r}) if r<R else Counter()
    for signature,mult in edge._profiles(t,False):
        for _,h in signature:
            counts[h] += mult
    if sum(h*k for h,k in counts.items())!=WHITE*r:
        raise ValueError("Single-edge wall incidence lost component rank")
    return {h:F(h*k,WHITE) for h,k in counts.items() if k}


def _edge_margins(parent,point):
    equations = dict(zip(parent["metadata"]["equality_labels"],parent["equations"],strict=True))
    result = [{} for _ in range(WHITE)]
    finite = [t for t in transport.mixed._types(False) if t[1]<=R]
    # Either endpoint gives the very same physical typed edge-component
    # counts. Requiring one complete representation avoids zero-extending
    # missing original coordinates of a proposal.
    for t in finite:
        row = equations[f"mixed_edge_type_{t[0]}{t[1]}"]
        spec = transport._spectator(t)
        scale = row[spec]
        sides = [[(v,c/scale) for v,c in row.items() if v==spec or v.startswith("mixed_finite_delete_")],
                 [(v,-c/scale) for v,c in row.items() if v.startswith("mixed_ideal_delete_")]]
        if any(c<=0 for terms in sides for _,c in terms):
            raise ValueError("Wrong typed component balance at a physical mixed edge")
        available = next((terms for terms in sides if all(v in point for v,_ in terms)),None)
        if available is None:
            return None
        for h,unit in _local_hist(t).items():
            f = result[h-1]
            for v,c in available:
                f[v] = f.get(v,F(0))+unit*c
    return result


def _statuses(n):
    return [(j,m) for j in range(n+1) for m in (
        (0,) if j in (0,n) else range(2,2*min(j,n-j)+1,2))]


def _layers(parent,point):
    slots = set(parent["variables"])
    edge_sides = _edge_margins(parent,point)
    if edge_sides is None:
        return None
    old = {b["name"]:b["entries"][0][0] for b in parent["blocks"]
           if b["name"].startswith(marked.BANK+"_")}
    rolemap = {}
    for group,face in (("triangle","triangles"),("quad","quadrilaterals"),("large","large_faces")):
        roles = [("count",face)]
        if group!="large":
            roles.extend((("ideal",group+"_ideal_corner"),("pf","coarse_paid_"+group+"_finite"),
                          ("pi","coarse_paid_"+group+"_ideal")))
        for code,name in roles:
            counted,_ = ranks._raw(name)
            for h,form in enumerate(counted,1):
                rolemap[h,group,code] = conic.times(F(h,WHITE),form)
    for h,sides in enumerate(edge_sides,1):
        rolemap[h,"mixed","sides"] = sides
        for role,pivot,mult in (("extra_sides","large_faces",-5),
                                ("residual_ideal_corner","triangle_ideal_corner",-1)):
            if h<=marked.hist.LOW:
                row = old[f"{marked.BANK}_{h}_{role}"]
                scale = F(mult,row[f"{marked.BANK}_{h}_{pivot}"])
                form = conic.times(scale,row)
            else:
                form = {f"{marked.hist.BANK}_{h}_{role}":F(h,WHITE)}
            rolemap[h,"large",role] = form
    for group,classes in (("triangle",status.TRIS),("quad",status.QUADS)):
        for j,m in classes:
            rolemap[group,j,m,"count"] = {status._class_name(group,j,m):F(1)}
            for endpoint,code in (("finite","pf"),("ideal","pi")):
                keys = [status._role_name(group,j,m,r) for r in (endpoint,"coarse_extra_"+endpoint)]
                rolemap[group,j,m,code] = {v:F(1) for v in keys if v in slots}
    rolemap["residual_mixed_sides"] = {status.RESIDUAL:F(1)}
    if any(v not in point for form in rolemap.values() for v in form):
        return None
    return rolemap


def _atoms(h):
    for group,s,k,classes in (("triangle",3,2,status.TRIS),("quad",4,1,status.QUADS)):
        for j,m in classes:
            for pf in range(s-j+1):
                for pi in range(j+1):
                    if pf+pi>=k:
                        yield group,False,{(h,group,"count"):1,(h,group,"ideal"):j,
                            (h,group,"pf"):pf,(h,group,"pi"):pi,(h,"mixed","sides"):m,
                            (group,j,m,"count"):1,(group,j,m,"pf"):pf,(group,j,m,"pi"):pi}
    for s in (5,6):
        for j,m in _statuses(s):
            yield "large",False,{(h,"large","count"):1,(h,"large","extra_sides"):s-5,
                (h,"large","residual_ideal_corner"):j,(h,"mixed","sides"):m,"residual_mixed_sides":m}
    for extra,j,m in ((1,0,0),(1,1,0),(2,1,2)):
        yield "large",True,{(h,"large","extra_sides"):extra,(h,"large","residual_ideal_corner"):j,
                            (h,"mixed","sides"):m,"residual_mixed_sides":m}


def _indices(roles):
    keys = tuple(roles)
    where = {v:i for i,v in enumerate(keys)}
    return keys,[[(group,ray,[(where[key],c) for key,c in col.items() if c])
                  for group,ray,col in _atoms(h)] for h in range(1,WHITE+1)]


def _proposal(keys,columns,values):
    import highspy as hs
    import numpy as np
    from scipy.sparse import coo_matrix
    rr,cc,coeff = [],[],[]
    nn = 0
    for pool in columns:
        for _,_,col in pool:
            for i,c in col:
                rr.append(nn); cc.append(i); coeff.append(float(c))
            nn += 1
    n = len(keys)
    matrix = coo_matrix((coeff,(rr,cc)),shape=(nn,n)).tocsr()
    scale = max(map(abs,values),default=0)
    if not scale:
        return None,"zero_mass"
    lp = hs.HighsLp()
    lp.num_col_,lp.num_row_ = n,nn
    lp.col_cost_ = np.array([float(v/scale) for v in values])
    lp.col_lower_,lp.col_upper_ = -np.ones(n),np.ones(n)
    lp.row_lower_,lp.row_upper_ = np.zeros(nn),np.full(nn,hs.kHighsInf)
    lp.a_matrix_.format_ = hs.MatrixFormat.kRowwise
    lp.a_matrix_.num_col_,lp.a_matrix_.num_row_ = n,nn
    lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_ = matrix.indptr,matrix.indices,matrix.data
    engine = hs.Highs()
    for key,val in dict(threads=1,parallel="off",output_flag=False,solver="simplex",time_limit=20.).items():
        if engine.setOptionValue(key,val)!=hs.HighsStatus.kOk:
            raise RuntimeError("HiGHS rejected a mixed-wall pricing option")
    if engine.passModel(lp)==hs.HighsStatus.kError or engine.run()==hs.HighsStatus.kError:
        return None,"numerical_error"
    sol = engine.getSolution()
    return (sol.col_value if sol.value_valid else None),str(engine.getModelStatus())


def _dot(c,x):
    return sum(x[i]*v for i,v in c)


def _repair(raw,keys,columns):
    where = {key:i for i,key in enumerate(keys)}
    y = list(raw)
    for h,pool in enumerate(columns,1):
        extra = where[h,"large","extra_sides"]
        needs = [F(-_dot(col,y),dict(col)[extra]) for _,ray,col in pool if ray]
        y[extra] += max(0,max(needs))
        for group in ("triangle","quad","large"):
            low = min(_dot(col,y) for g,ray,col in pool if not ray and g==group)
            if low<0:
                y[where[h,group,"count"]] -= low
        if any(_dot(col,y)<0 for _,_,col in pool):
            raise ValueError("A mixed-rank flag price has a negative physical column")
    return y


def _row(roles,y):
    return conic.plus(*(conic.times(c,form) for c,form in zip(y,roles.values(),strict=True) if c))


def price(parent,point):
    roles = _layers(parent,point)
    if roles is None:
        return [],dict(status="MISSING_MIXED_OR_FACE_MARGINALS")
    keys,cols = _indices(roles)
    values = [conic.value(form,point) for form in roles.values()]
    raw,stat = _proposal(keys,cols,values)
    if raw:
        for width in (1,8,64,512,8192,65536,1048576):
            v = [round(z*width) for z in raw]
            d = gcd(*v)
            if not d:
                continue
            y = _repair([z//d for z in v],keys,cols)
            slack = sum(z*c for z,c in zip(y,values,strict=True))
            if slack<0:
                row = _row(roles,y)
                if conic.value(row,point)!=slack:
                    raise ValueError("Original mixed-side flag price disagrees with source slack")
                proof = dict(coefficients=[[i,c] for i,c in enumerate(y) if c],slack=slack)
                return [(BANK,row,proof)],dict(status=stat,columns=sum(map(len,cols)),separated=True)
    return [],dict(status=stat,columns=sum(map(len,cols)),separated=False)


def verify(parent,point,rows):
    if not rows:
        return dict(verified_rows=0)
    roles = _layers(parent,point)
    if roles is None:
        raise ValueError("Missing an original mixed flag margin")
    keys,cols = _indices(roles)
    for _,row,proof in rows:
        y = [F(0)]*len(keys)
        for i,s in proof["coefficients"]:
            if type(i)!=int or not 0<=i<len(keys) or y[i] or not F(s):
                raise ValueError("Invalid sparse mixed flag multiplier")
            y[i]=F(s)
        if (any(_dot(col,y)<0 for pool in cols for _,_,col in pool)
                or _row(roles,y)!=row or F(proof["slack"])>=0 or conic.value(row,point)!=F(proof["slack"])):
            raise ValueError("Exact mixed-edge-to-polygon flag verification failed")
    return dict(verified_rows=len(rows),marked_ranks=WHITE,all_columns=sum(map(len,cols)))


def local_checks():
    # A3 + A1^53 is an honest rank-56 edge forest. After deleting a path
    # endpoint the A3 becomes A2, after deleting its midpoint it becomes
    # two A1s, and deleting a spectator leaves the A3 intact.
    literal = Counter()
    for deleted in range(R):
        parts = ([2]+[1]*53 if deleted in (0,2) else [1]*55 if deleted==1 else [3]+[1]*52)
        for h in parts:
            literal[h] += F(h,WHITE)
    native = Counter(_local_hist(("A",3)))
    for h,c in _local_hist(("A",1)).items():
        native[h] += 53*c
    if native!=literal or sum(literal.values())!=R:
        raise ValueError("Full mixed-edge single deletion and fractional wall mark disagree")
    for n in range(5,10):
        words = set()
        for colors in product((0,1),repeat=n):
            j,m = status._status(colors)
            words.add((j,m))
            if n<=6:
                continue
            repeat = next((i for i in range(n) if colors[i]==colors[(i+1)%n]),None)
            if repeat is None:
                short = colors[2:]
                expect = (j-1,m-2)
            else:
                short = colors[:repeat]+colors[repeat+1:]
                expect = (j-colors[repeat],m)
            if status._status(short)!=expect:
                raise ValueError("Residual polygon shortening lost its cyclic boundary count")
        if words!=set(_statuses(n)):
            raise ValueError("Missing residual polygon color status")
    return dict(physical_rank=R,all_marked_ranks=WHITE,literal_mixed_edge=True,
                all_cyclic_binary_patterns_through_size=9,unbounded_residual_recession_rays=3)
