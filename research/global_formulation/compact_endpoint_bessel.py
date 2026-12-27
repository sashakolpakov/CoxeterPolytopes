"""The tangent vectors to the other diameter end and to the transverse maximum share one plane."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement

from . import conic
from .compact_nine_traces import trace_forms

NOTE = "research/global_formulation/compact_endpoint_bessel.md"
CELLS = (("D9","D9"), ("D9","E8:1"))
R, A, B, U, V = range(5)
LETTERS = "rabxy"


def product(*raw):
    return tuple(sorted(i for part in raw for i in part))


def plus(terms):
    result = defaultdict(Q)
    for scale, expr in terms:
        for k,v in expr.items():
            result[k] += scale*v
    return {k:v for k,v in result.items() if v}


def pair_entry(types,i,j):
    """Pull back the parent's degree-two endpoint and marked registry in its given orientation."""
    def order(s):
        return (0,s) if isinstance(s,int) else (1,s)
    def reverse(s):
        if isinstance(s,int):
            return s+9 if 2<=s<=10 else s-9 if 11<=s<=19 else s
        if s in ("a","b"):
            return "b" if s=="a" else "a"
        assert s[0] in "hk"
        return ("k" if s[0]=="h" else "h")+s[1:]
    ij = tuple(sorted((i,j),key=order))
    if types[0]==types[1]:
        flipped = tuple(sorted((reverse(i),reverse(j)),key=order))
        ij = min(ij,flipped,key=lambda p: tuple(map(order,p)))
    tag = "_".join(types).replace(":","_")
    prefix = "diameter_"+tag if all(isinstance(k,int) for k in ij) else "tubemark_"+tag+"_m"
    return prefix+"_"+str(ij[0])+"_"+str(ij[1])


def det_terms():
    """det Gram(F,H,d), in scalar r,a,b,x=F.d,y=H.d; d is unit."""
    return [(Q(-1),(R,R)), (Q(-1),(R,R,A,A)), (Q(1),(R,R,R,R)), (Q(2),(R,A,B)),
            (Q(-1),(R,R,B,B)), (Q(-1),(A,A,U,U)), (Q(1),(R,R,U,U)), (Q(-1),(V,V)),
            (Q(1),(R,R,V,V)), (Q(2),(A,U,V)), (Q(-2),(R,B,U,V))]


def schema(types):
    assert types in CELLS and types[0]=="D9"
    C = trace_forms()[2]["D9"]
    assert C[1][1] == 4
    co = [c/2 for c in C[1]]
    scalars = [{1:1},{"a":1},{"b":1},{2+i:v for i,v in enumerate(co)},
               {"h"+str(i):v for i,v in enumerate(co)}]
    tag = "endpoint_bessel_"+"_".join(types).replace(":","_")+"_"
    variables = []
    registry = {}
    for degree in range(5):
        for powers in combinations_with_replacement(range(5),degree):
            if degree>=3:
                key = tag+"m_"+"".join(LETTERS[i] for i in powers)
                variables.append(key)
                registry[powers] = {key:1}
            else:
                left,right = ([{0:1}]*(2-degree) + [scalars[k] for k in powers])
                registry[powers] = plus((v*w,{pair_entry(types,i,j):1})
                                         for i,v in left.items() for j,w in right.items())
    assert len(variables)==105 and len(registry)==126
    return tag,variables,registry


def build(available):
    registered = set(available)
    rows, new = [], []
    coords = tuple(range(5))
    first = [(),*((k,) for k in coords)]
    basis = [*first,*combinations_with_replacement(coords,2)]
    assert len(basis)==21
    for types in CELLS:
        tag,variables,m = schema(types)
        new.extend(variables)
        rows.append(dict(name=tag+"moments",entries=[[m[product(i,j)] for j in basis] for i in basis]))
        for k in coords:
            block = [[plus([(1,m[product(i,j)]),(-1,m[product(i,j,(k,k))])]) for j in first] for i in first]
            rows.append(dict(name=tag+"bounded_"+LETTERS[k],entries=block))
        slack = plus((c,m[product(idx)]) for c,idx in det_terms())
        rows.append(dict(name=tag+"tangent_gram_determinant",entries=[[slack]]))
    assert len(new)==len(set(new))==210 and len(rows)==14 and not registered.intersection(new)
    allowed = registered|set(new)
    assert all(f.keys()<=allowed for row in rows for line in row["entries"] for f in line)
    return new,{},rows


def forced_price(point, types=("D9","D9")):
    _,_,m = schema(types)
    value = lambda *idx: conic.value(m[product(idx)],point)
    mass=value()
    if mass==0:
        return dict(mass=0,forced_slack=Q(0))
    assert mass==1
    r,a,b = (value(i) for i in (R,A,B))
    assert all(value(i,i)==value(i)**2 for i in (R,A,B))
    values = {R:r,A:a,B:b}
    def forced(idx):
        const = Q(1)
        rest = []
        for i in idx:
            if i in values:
                const *= values[i]
            else:
                rest.append(i)
        assert len(rest)<=2
        return const*value(*rest)
    price=sum(q*forced(idx) for q,idx in det_terms())
    E=1-r*r
    N=a*a-r*r
    cross=a-r*b
    k=cross/E
    v2=N-cross*k
    xx,xy,yy=(value(U,U),value(U,V),value(V,V))
    residual=yy-2*k*xy+k*k*xx
    assert v2>0 and E>0 and E*v2==E*N-cross*cross
    assert price==E*v2-v2*xx-E*residual
    projected_fraction=xx/E
    return dict(mass=mass,r=r,a=a,b=b,first_axial_mean=value(U),first_axial_square=xx,
                mixed_axial_square=xy,second_axial_square=yy,orthogonal_norm_squared=v2,
                normalized_first_axial_square=projected_fraction,
                normalized_orthogonal_axial_square=residual/v2,
                normalized_slack=1-projected_fraction-residual/v2,forced_slack=price)
