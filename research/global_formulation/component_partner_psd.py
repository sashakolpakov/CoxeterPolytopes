"""First-order Gram matrices of complete finite and cusp component populations.

Each actual vertex contributes [1;Y][1;Y]^T with weight 1/f2 (finite) or
V/f2 (ideal), where Y_U counts native occurrences of type U. Thus the
diagonal second is P_UU+first_U, and off-diagonal is P_UV. Mass equals
sum r_U first_U / R, with R=57 or 56 respectively. Every rational scalar
Gram test is necessary, as is (b.Y-k)(b.Y-k-1)>=0 for integer b,k.
Numerical eigenvectors propose directions only. Retention and replay
use rational arithmetic. The rank relation gives a checked null vector.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd
import os
from . import conic, marked_wall_partners as partners, projected_soplex as native
from . import shared_mixed_edges as mixed
from .moments import Program

BANK = "component_partner_psd"
SOURCE = "research/global_formulation/component_partner_psd.py"
SOURCES = tuple(sorted(set((*partners.SOURCES,SOURCE,"research/global_formulation/projected_soplex.py"))))
ZERO,ONE,N = F(0),F(1),mixed.N
LIMIT = 16


def _side(parent,side,pop,unit,rank,point):
    types = sorted(pop)
    n = len(types)
    original = set(parent["variables"])
    measure = mixed.FINITE if side=="finite" else mixed.IDEAL
    second = {tuple(sorted(m)):v for m,v in parent["metadata"]["moment_coordinates"][measure]
              if len(m)==2 and all(s.startswith("u_") for s in m)}
    matrix = [[ZERO]*(n+1) for _ in range(n+1)]
    forms,mass = {},{}
    def entry(i,j,f):
        if not set(f)<=original or any(v not in point or isinstance(point[v],float) for v in f):
            raise ValueError("Missing exact registered population coordinate")
        forms[i,j] = f
        q = sum((c*F(point[v]) for v,c in f.items()),ZERO)
        matrix[i][j] = matrix[j][i] = q
    for i,t in enumerate(types,1):
        entry(0,i,{pop[t]:unit})
        partners._add(mass,pop[t],unit*F(t[1],rank))
        for j in range(i,n+1):
            v = types[j-1]
            if t[1]+v[1]>rank:
                if t==v:
                    entry(i,i,{pop[t]:unit})
                continue
            name = second.get(partners._moment_key(t,v))
            if name is None:
                f = {partners._pair_name(side,t,v):ONE}
                if t==v:
                    partners._add(f,pop[t],unit)
            else:
                f = {name:unit*N}
            entry(i,j,f)
    entry(0,0,mass)
    null = [-rank,*[t[1] for t in types]]
    if any(sum((a*b for a,b in zip(row,null,strict=True) if a),ZERO) for row in matrix):
        raise ValueError("The source point violates the registered physical rank equations")
    return forms,matrix,types


def _primitive(vector):
    entries = [(i,int(c)) for i,c in vector if c]
    if not entries:
        return ()
    d = 0
    for _,c in entries:
        d = gcd(d,abs(c))
    if entries[0][1]<0:
        d = -d
    return tuple((i,c//d) for i,c in entries)


def _moments(matrix,b):
    linear = sum((c*matrix[0][i] for i,c in b if matrix[0][i]),ZERO)
    square = sum((c*c*matrix[i][i] for i,c in b if matrix[i][i]),ZERO)
    for (i,a),(j,c) in combinations(b,2):
        if matrix[i][j]:
            square += 2*a*c*matrix[i][j]
    return linear,square


def _row(forms,b,alpha,beta):
    row = {}
    partners._axpy(row,beta,forms[0,0])
    for i,c in b:
        partners._axpy(row,alpha*c,forms[0,i])
        partners._axpy(row,c*c,forms[i,i])
    for (i,a),(j,c) in combinations(b,2):
        if (i,j) in forms:
            partners._axpy(row,2*a*c,forms[i,j])
    return row


def _ab(rule,offset):
    s = F(offset)
    if rule=="psd":
        return 2*s,s*s
    if rule!="integer_gap" or s.denominator!=1:
        raise ValueError("Invalid population test")
    return -(2*s+1),s*(s+1)


def _spectral(matrix):
    import numpy as np
    scale = max((abs(a) for row in matrix for a in row),default=ZERO)
    if not scale:
        return
    M = np.array([[float(c/scale) for c in row] for row in matrix])
    diagonal = np.sqrt(np.maximum(np.abs(M.diagonal()),1.e-12))
    for d in (np.ones(len(matrix)),diagonal):
        vals,vecs = np.linalg.eigh((M/d[:,None])/d[None,:])
        for j in range(min(8,len(matrix))):
            if vals[j]>=0:
                break
            v = vecs[:,j]/d
            v /= np.max(np.abs(v))
            for width in (8,64,512,65536):
                yield _primitive(enumerate(np.rint(width*v).astype(int)))


def _pair_vectors(matrix):
    for i,row in enumerate(matrix):
        if row[i]<0:
            yield ((i,1),)
        for j in range(i+1,len(matrix)):
            c = row[j]
            if not c:
                continue
            a,d = row[i],matrix[j][j]
            if a<0 or d<0 or a*d>=c*c:
                continue
            if a:
                ratio = c/a
                u = ratio.limit_denominator(32)
                if a*u*u-2*c*u+d>=0:
                    u = ratio
                yield _primitive(((i,-u.numerator),(j,u.denominator)))
            else:
                k = 1+d//(2*abs(c))
                yield _primitive(((i,-k if c>0 else k),(j,1)))


def _price(matrix):
    mass = matrix[0][0]
    if mass<0:
        raise ValueError("Negative physical population mass")
    active = [i for i in range(1,len(matrix)) if matrix[0][i]]
    proposals = set(_pair_vectors(matrix))
    proposals.update(_spectral(matrix))
    probes = {((i,1),) for i in range(1,len(matrix))}
    for i,j in combinations(active,2):
        for s in (-1,1):
            probes.add(((i,1),(j,s)))
    top = sorted(sorted(active,key=lambda i:(-abs(matrix[0][i]),i))[:12])
    for i,j,k in combinations(top,3):
        for a,b in product((-1,1),repeat=2):
            probes.add(((i,1),(j,a),(k,b)))
    pool = {}
    def check(rule,offset,b,linear,square):
        alpha,beta = _ab(rule,offset)
        slack = square+alpha*linear+beta*mass
        if slack<0:
            score = slack/(1+sum(c*c for _,c in b)+F(offset)**2)
            pool[rule,F(offset),b] = score,slack
    for vector in sorted(proposals):
        if not vector:
            continue
        b = tuple((i,c) for i,c in vector if i)
        linear,square = _moments(matrix,b)
        a = vector[0][1] if vector[0][0]==0 else 0
        check("psd",a,b,linear,square)
        if b:
            probes.add(_primitive(b))
    for b in sorted(probes):
        linear,square = _moments(matrix,b)
        if mass:
            mean = linear/mass
            offset = (-mean).limit_denominator(128)
            # Keep one witness per centered direction. Retain the exact
            # minimizer when its shorter approximation misses a violation.
            if square+2*offset*linear+offset*offset*mass>=0:
                offset = -mean
            check("psd",offset,b,linear,square)
            check("integer_gap",mean.numerator//mean.denominator,b,linear,square)
        else:
            check("psd",0,b,linear,square)
    ordered = sorted(pool,key=lambda k:(pool[k][0],len(k[2]),k))
    first = [next((k for k in ordered if k[0]==rule),None) for rule in ("psd","integer_gap")]
    chosen = list(dict.fromkeys([*(k for k in first if k is not None),*ordered]))
    return chosen,pool,dict(exact_violating_directions=len(pool),active_first_moments=len(active),
                            order=len(matrix),mass=mass)


def _sides(parent):
    if "marked_wall_face_payments" not in parent["metadata"]:
        raise ValueError("Requires the complete physical and cusp partner tables")
    finite,ideal,sf,si = mixed._populations(parent)
    return (("finite",finite,sf/N**3,N),("ideal",ideal,si/N,N-1))


def _value(row,point):
    if any(isinstance(point[v],float) for v in row):
        raise ValueError("Use rational original coordinates")
    return sum((c*F(point[v]) for v,c in row.items()),ZERO)


def _hash(value):
    return conic.digest_bytes(conic.canonical(value))


def extend(parent,point):
    if BANK in parent["metadata"]:
        raise ValueError("Repeated component-partner PSD price")
    fd,owner = native._lock()
    try:
        import numpy as np
        p,sections = Program(),{}
        for side,pop,unit,rank in _sides(parent):
            forms,matrix,types = _side(parent,side,pop,unit,rank,point)
            candidates,pool,stats = _price(matrix)
            rows = []
            for rule,offset,b in candidates:
                if len(rows)>=LIMIT:
                    break
                alpha,beta = _ab(rule,offset)
                row = _row(forms,b,alpha,beta)
                slack = _value(row,point)
                if slack!=pool[rule,offset,b][1] or slack>=0:
                    raise ValueError("Scientific row differs from its exact Gram price")
                label = f"{BANK}_{side}_{rule}_{len(rows)}"
                before = len(p.blocks)
                p.ge(label,row)
                if len(p.blocks)>before:
                    rows.append(dict(rule=rule,offset=offset,terms=list(b),row_sha256=_hash(row),
                                     original_slack=slack,label=label))
            sections[side] = dict(stats,rows=rows,type_order=types,rank_kernel_verified=True)
        if owner!=os.getppid():
            raise RuntimeError("Scientific watchdog ownership changed")
    finally:
        os.close(fd)
    details = dict(sections=sections,source_point_sha256=_hash(point),numpy_version=np.__version__,
        added_variables=0,added_equalities=0,added_scalar_rows=len(p.blocks),
        status="EXACT_SEPARATING_ROWS" if p.blocks else "NO_SEPARATING_ROW_FOUND",
        retained_direction_limit_per_side=LIMIT)
    if not p.blocks:
        return parent,details
    child = conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                        dict(parent["metadata"],**{BANK:details}))
    return child,details


def verify_pricing(parent,point,details):
    if details["source_point_sha256"]!=_hash(point):
        raise ValueError("Different scientific source point for partner pricing replay")
    result = {}
    seen = set()
    for side,pop,unit,rank in _sides(parent):
        forms,matrix,types = _side(parent,side,pop,unit,rank,point)
        section = details["sections"][side]
        if (tuple(map(tuple,section["type_order"]))!=tuple(types) or F(section["mass"])!=matrix[0][0]
                or len(section["rows"])>LIMIT):
            raise ValueError("Wrong type ordering, physical mass or direction cap in replay")
        slacks = []
        for record in section["rows"]:
            b = tuple(map(tuple,record["terms"]))
            if (b!=tuple(sorted(b)) or len(set(i for i,_ in b))!=len(b)
                    or any(type(i)!=int or not 1<=i<len(matrix) or type(c)!=int or not c for i,c in b)):
                raise ValueError("Expected sparse nonzero integer population coefficients")
            alpha,beta = _ab(record["rule"],record["offset"])
            row = _row(forms,b,alpha,beta)
            linear,square = _moments(matrix,b)
            slack = square+alpha*linear+beta*matrix[0][0]
            if not row:
                raise ValueError("Empty separating form")
            scale = max(abs(c) for c in row.values())
            canonical = _hash(conic.times(ONE/scale,row))
            if (slack>=0 or slack!=F(record["original_slack"]) or _value(row,point)!=slack or
                    _hash(row)!=record["row_sha256"] or canonical in seen):
                raise ValueError("Invalid, duplicate or nonseparating original-row partner test")
            seen.add(canonical)
            slacks.append(slack)
        result[side] = slacks
    total = sum(map(len,result.values()))
    state = "EXACT_SEPARATING_ROWS" if total else "NO_SEPARATING_ROW_FOUND"
    if total!=details["added_scalar_rows"] or state!=details["status"]:
        raise ValueError("Inconsistent recorded partner PSD status")
    return dict(status=state,exact_negative_slacks=result,original_rows_replayed=total)


def local_checks():
    # True formal populations (A1,A2)=(3,0) with weight 1/3 or (1,1)
    # with weight 2/3. A1^2 is represented, the cross factorial is latent,
    # and A2 restores its first on the diagonal at this rank.
    u,v = ("A",1),("A",2)
    unit = F(7,13)
    name = partners._pair_name("finite",u,v)
    point = {"u":F(5,3)/unit,"v":F(2,3)/unit,"uu":F(11,3)/(unit*N),name:F(2,3)}
    stub = conic.model(point,[],[],dict(moment_coordinates={mixed.FINITE:[[["u_A1","u_A1"],"uu"]]}))
    forms,G,_ = _side(stub,"finite",{u:"u",v:"v"},unit,3,point)
    if G!=[[ONE,F(5,3),F(2,3)],[F(5,3),F(11,3),F(2,3)],[F(2,3),F(2,3),F(2,3)]]:
        raise ValueError("The factorial moment fixture failed physical normalization")
    for a,i,j in product(range(-2,3),repeat=3):
        b = tuple((k,c) for k,c in ((1,i),(2,j)) if c)
        truth = F((a+3*i)**2,3)+F(2*(a+i+j)**2,3)
        if _value(_row(forms,b,*_ab("psd",a)),point)!=truth:
            raise ValueError("Wrong literal weighted integer-square sum")
        if _value(_row(forms,b,*_ab("integer_gap",a)),point)<0:
            raise ValueError("Partner integrality excluded a true integer population")
    # Rank-one PSD example with a fractional harmonic that violates an
    # integer gap while satisfying the rank sum and positive factorials.
    y = (ONE,F(3,2),F(7,4))
    fractional = [[a*b for b in y] for a in y]
    linear,square = _moments(fractional,((1,1),))
    alpha,beta = _ab("integer_gap",1)
    if (y[1]+2*y[2]!=5 or square+alpha*linear+beta!=-F(1,4)
            or any(fractional[i][i]<y[i] for i in (1,2))):
        raise ValueError("Wrong PSD/integrality distinction in fractional fixture")
    # All two-coordinate principal minors hold, but a full 3-coordinate
    # rational test separates.
    bad = [[ONE,ONE,ONE],[ONE,ONE,ZERO],[ONE,ZERO,ONE]]
    linear,square = _moments(bad,((1,1),(2,1)))
    if list(_pair_vectors(bad)) or square-4*linear+4!=-2:
        raise ValueError("The full Gram fixture failed beyond its two-coordinate minors")
    return dict(physical_gram_square_replayed=True,exact_rank_nullity=True,
                beyond_pair_minor_slack="-2",psd_fractional_gap="-1/4")
