"""A finite rational LP of cubical face graphs on either parity tail from 57.

Let t=1/n. A normalized graph or d-face port is its physical count divided
by f2*binom(n,d); four-face bins use d=4. Except for the unit port, all
base quantities are nonnegative. For every such x the LP uses seven
Bernstein coordinates binom(6,i)*(first*t)^i*(1-first*t)^(6-i)*x.
Thus a polynomial of degree <=6 times x is a linear form. Multiplying
each common incidence equation or inequality by these basis functions
keeps all sectors and shared ports in identical t coordinates.

The native moment coordinates are
  M[g,a,b] = t^6/f2 * sum omega * binom(r-s_g,a) * binom(n-r,b).
At a finite vertex each component has omega=1. At a cusp with product of
simplices link and V link vertices, factor i has omega=V/(r_i+1).
All census and signed-edge equations reuse this single population per
sector and component family. Norms of these populations are tied to the
total finite-vertex and ideal-link-vertex ports by sum r=n at a finite
vertex and sum r_i=n-1 at a cusp. The domain is n=first+2u for integer
u>=0, first=57 or 58; the Bernstein support also includes intermediate
real t in [0,1/first]. This is an outer relaxation and not an assertion
that arbitrary feasible moments come from one rank or dimension.

The graph flag lift, unbounded native diagrams, rank inequalities, exact
finite-vertex edge costs and the two coface count arguments are detailed
in the source modules below. In particular an ideal graph port counts
simple cubical corners from one varying factor, not all cusp face stars.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import hashlib
import json

from . import conic, data, obstruction_flag_transport as transport
from . import tail_cubical_polynomial_supply as supply, tail_obstruction_incidence as cofaces
from . import tail_cubical_coface_budget as higher

DEGREE = 6
# shift, least rank, optional fixed rank.
GROUPS = {
    "finite_path":(0,1,None), "finite_D":(4,4,None),
    "ideal_path":(0,2,None), "ideal_A":(0,1,None),
    "ideal_B":(3,3,None), "ideal_D":(5,5,None), "ideal_D4":(4,4,4),
    **{f"{s}_E{r}":(r,r,r) for s in ("finite","ideal") for r in (6,7,8)}
}
BINS = [*(f"count_h{i}" for i in range(5,10)), "count_h_large", "count_K_large"]
SEVEN_PROOFS = ("results/global_cubical_axis_partition_result_20261203.json",
                "results/global_cubical_seven_oracle_result_20261203.json")
SOURCES = tuple(sorted({*cofaces.SOURCES,*supply.SOURCES,*transport.graphs.SOURCES,*higher.SOURCES,*SEVEN_PROOFS,
                        "research/global_formulation/cubical_seven_oracle.py",
                        "research/global_formulation/obstruction_flag_transport.py",
                        "research/global_formulation/tail_joint_graph_lp.py"}))


def _mul(left, right):
    total = Counter()
    for p,a in left.items():
        for q,b in right.items():
            total[p+q] += a*b
    return {k:v for k,v in total.items() if v}


@cache
def dimension_polynomial(d, scale=DEGREE):
    """Ascending powers of t in t^scale*binom(n,d), n=1/t."""
    if not 0<=d<=scale<=DEGREE+1:
        raise ValueError("Face denominator exceeds the tail moment degree")
    value = {scale-d:F(1,factorial(d))}
    for j in range(1,d):
        value = _mul(value,{0:1,1:-j})
    return value


def _var(name,i):
    return f"b{i}_{name}"


def _moment(g,a,b):
    return f"m_{g}_{a}_{b}"


def _term(g,a,b,c):
    if GROUPS[g][2] is not None and a>0:
        return {}
    return {_moment(g,a,b):F(c)} if c else {}


def _bern(name, poly, first):
    """x p(t) expressed in the degree-six Bernstein coordinates of x."""
    if any(not 0<=p<=DEGREE for p in poly):
        raise ValueError("Tail polynomial outside the retained degree")
    row = {}
    for i in range(DEGREE+1):
        c = sum(a*F(comb(i,p),comb(DEGREE,p)*first**p)
                for p,a in poly.items() if p<=i)
        if c:
            row[_var(name,i)] = c
    return row


def _graph_host(g,d):
    if g in ("finite_path","ideal_path","ideal_A"):
        affine_cycle = g=="ideal_A"
        kind,rank = ("A",d if affine_cycle else d)
        host = data.graph(kind,rank,affine_cycle)
        h = transport.visible(host,tuple(range(d)))
        return {(h,d):1} if g=="finite_path" else {(h,d):1,(h,d-1):1}
    affine = g.startswith("ideal")
    label = g.split("_",1)[1]
    shift,_,fixed = GROUPS[g]
    if fixed is not None:
        return {(h,0):c for h,c in transport.copies(label[0],fixed,affine,d).items()}
    host = data.graph(label,shift+d,affine)
    rigid = [i for i,adj in enumerate(host) if len(adj)!=2]
    chain = [i for i,adj in enumerate(host) if len(adj)==2]
    if len(chain)!=d:
        raise ValueError("Wrong unbounded-rank graph shift")
    result = Counter()
    for a in range(d+1):
        for selected in combinations(rigid,d-a):
            h = transport.visible(host,(*selected,*chain[:a]))
            result[h,a] += 1
    return dict(result)


_graph_host = cache(_graph_host)


def _native_port(phase,d,h):
    return conic.plus(*(_term(g,a,0,c)
        for g in GROUPS if g.startswith(phase+"_")
        for (mask,a),c in _graph_host(g,d).items() if h==mask))


def _graph_supply(d,k,branch):
    keys = supply.coefficients(d,k,branch)
    terms = []
    for (tag,a,b),c in keys.items():
        g = "finite_"+tag
        terms.append(_term(g,a,b,c))
        if tag=="D" and a:
            # binom(r-3,a) = binom(r-4,a)+binom(r-4,a-1).
            terms.append(_term(g,a-1,b,c))
    return conic.plus(*terms)


def _raw(name):
    if name in BINS:
        return "hist_"+name,4
    if name in {f"count_f{d}" for d in range(4,8)}:
        return "hist_"+name,int(name[-1])
    for d in range(2,8):
        if name == cofaces.growth.cube_name(d):
            return f"cubical_compact_count_{d}",d
        if name == f"ideal_vertex_cube_f{d}":
            return f"cubical_noncompact_count_{d}",d
    raise ValueError("Undefined face-count normalization: "+name)


def _coface_poly(first, higher_dimensional=False):
    u = {-1:F(1,2),0:F(-first,2)}
    result = {}
    families = higher.symbolic_rows(first) if higher_dimensional else cofaces.tail_coefficients(first)
    for label,columns in families.items():
        # t^p binom(n,p) and t^p (n-p+1) binom(n,p-1) are of degree p-1.
        # The simplex contribution t^p binom(n,4) has the same degree bound.
        scale = int(label.rsplit("_",1)[1]) if higher_dimensional else DEGREE
        polynomials = {}
        power = {0:F(1)}
        for row in columns:
            for var,c in row.items():
                name,d = _raw(var)
                poly = _mul(dimension_polynomial(d,scale),power)
                store = polynomials.setdefault(name,Counter())
                store.update({p:c*x for p,x in poly.items()})
            power = _mul(power,u)
        result[label] = {v:{p:a for p,a in ps.items() if a} for v,ps in polynomials.items()}
    return result


def _binomial_rows(rows,eqs,first):
    for g,(shift,minimum,fixed) in GROUPS.items():
        for a in range(DEGREE+1 if fixed is None else 1):
            for b in range(DEGREE+1-a):
                tag = f"{g}_{a}_{b}"
                current = _term(g,a,b,1)
                rows["positive_"+tag] = current
                if a+b==DEGREE:
                    continue
                rank = conic.plus(_term(g,a+1,b,a+1),_term(g,a,b,shift+a))
                complement = conic.plus(_term(g,a,b+1,b+1),_term(g,a,b,b))
                rows["tail_dimension_"+tag] = conic.plus(rank,complement,conic.times(-first,current))
                if g.startswith("ideal"):
                    rows["proper_rank_"+tag] = conic.plus(complement,conic.times(-1,current))
                if fixed is None and minimum>shift+a:
                    rows["minimum_rank_"+tag] = conic.plus(rank,conic.times(-minimum,current))
    finite_mass = _bern("finite_vertices",{5:1},first)
    cusp_mass = _bern("ideal_link_vertices",{5:1,6:-1},first)
    for g,(s,_,_) in GROUPS.items():
        if g.startswith("finite"):
            finite_mass = conic.plus(finite_mass,_term(g,0,0,-s),_term(g,1,0,-1))
        else:
            # r(r+1) = s(s+1)+(2s+2)binom(r-s,1)+2binom(r-s,2).
            cusp_mass = conic.plus(cusp_mass,_term(g,0,0,-s*(s+1)),
                                   _term(g,1,0,-2*s-2),_term(g,2,0,-2))
    eqs["finite_vertex_population"] = finite_mass
    eqs["ideal_vertex_link_population"] = cusp_mass


@cache
def _seven_exclusions():
    root = Path(__file__).resolve().parents[2]
    checks = []
    for source in SEVEN_PROOFS:
        record = json.loads((root/source).read_text())
        for path,sha in record["bindings"].items():
            # The receipts used absolute paths at generation. Resolve their
            # repository suffix also when the checkout has been relocated.
            parts = Path(path).parts
            if "CoxeterPolytopes" not in parts:
                raise ValueError("Unknown source in the seven-cube proof receipt")
            relative = Path(*parts[parts.index("CoxeterPolytopes")+1:])
            if hashlib.sha256((root/relative).read_bytes()).hexdigest()!=sha:
                raise ValueError("Seven-cube proof binding changed: "+str(relative))
        result = record["checks"].get("seven_axis_check",record["checks"])
        if result["short_cycle_survivors"]!=672 or result["all_vertex_shape_survivors"]!=0:
            raise ValueError("The archived seven-cube obstruction was not proved")
        checks.append(source)
    return tuple(checks)


@cache
def build(first):
    if first not in (57,58):
        raise ValueError("Expected the odd or even tail starting at 57 or 58")
    slots,ports,base_rows,base_eqs = transport.tail_block()
    seven_proofs = _seven_exclusions()
    base = [*slots,*ports,*("hist_"+h for h in BINS),*(f"hist_count_f{d}" for d in range(4,8)),
            "cubical_compact_count_7","cubical_noncompact_count_7","hist_count_K4",
            "finite_vertices","ideal_link_vertices","unit"]
    rows,eqs = {}, {}
    for x in base:
        for i in range(DEGREE+1):
            rows["positive_"+_var(x,i)] = {_var(x,i):F(1)}
    base_rows = dict(base_rows)
    base_eqs = dict(base_eqs)
    base_rows["hist_large_minimum"] = {"hist_count_K_large":1,"hist_count_h_large":-10}
    base_rows["tesseract_bin"] = {"hist_count_h8":1,"cubical_compact_count_4":-1,"cubical_noncompact_count_4":-1}
    base_eqs["all_four_faces"] = {"hist_count_f4":-1,**{"hist_"+v:1 for v in BINS if v!="count_K_large"}}
    base_eqs["all_four_face_facets"] = {"hist_count_K4":-1,"hist_count_K_large":1,
                                        **{f"hist_count_h{i}":i for i in range(5,10)}}
    for p in range(5,8):
        compact = f"cubical_compact_count_{p}"
        ideal = f"cubical_noncompact_count_{p}"
        base_rows[f"total_faces_dominate_cubes_{p}"] = {f"hist_count_f{p}":1,compact:-1,ideal:-1}
        if p == 7:
            base_eqs["seven_compact_excluded"] = {compact:1}
            base_eqs["seven_noncompact_excluded"] = {ideal:1}
    for supplied,target in ((base_rows,rows),(base_eqs,eqs)):
        for label,row in supplied.items():
            for i in range(DEGREE+1):
                target[f"{label}_b{i}"] = {_var(x,i):F(c) for x,c in row.items()}
    eqs["unit_probability"] = conic.plus(_bern("unit",{0:1},first),{"":F(-1)})
    rows["normalized_square_count"] = conic.plus(_bern("unit",{6:1},first),
        *(conic.times(-1,_bern(v,dimension_polynomial(2),first))
          for v in ("cubical_compact_count_2","cubical_noncompact_count_2")))
    _binomial_rows(rows,eqs,first)
    for port,tag in ports.items():
        if tag[0]=="supply":
            _,sector,d,h = tag
            eqs["bind_"+port] = conic.plus(_bern(port,dimension_polynomial(d),first),conic.times(-1,_native_port(sector,d,h)))
    for d in (4,5,6):
        minima = supply.costs.inventory(d)
        for branch,label in ((False,"connected"),(True,"branched")):
            for k,demand in enumerate(minima[label],3):
                if demand:
                    port = f"cubical_compact_count_{d}"
                    rows[f"signed_{d}_{label}_{k}"] = conic.plus(_graph_supply(d,k,branch),
                        conic.times(-demand,_bern(port,dimension_polynomial(d),first)))
    for mode in (False,True):
        for label,terms in _coface_poly(first,mode).items():
            rows["cofacet_"+label] = conic.plus(*(_bern(var,p,first) for var,p in terms.items()))
    all_names = sorted({v for row in (*rows.values(),*eqs.values()) for v in row if v})
    blocks = [dict(name=key,entries=[[row]]) for key,row in rows.items()]
    descriptor = dict(schema="cubical-joint-tail-moment-lp-v1",first=first,step=2,degree=DEGREE,
        normalized_base=base,graph_ports=ports,native_groups=GROUPS,equation_order=list(eqs),
        normalized_face_total_ports={d:f"hist_count_f{d}" for d in range(4,8)},
        higher_cofacet_row_scales={key:"t^"+key.rsplit("_",1)[1] for key in higher.aggregate_rows(first)},
        seven_cube_exclusion_inputs=seven_proofs,
        finite_lift="component occurrence / f2",ideal_lift="V_cusp / ((r+1)*f2)",
        t_bernstein="t=1/n; coordinate i is binom(6,i)*(first*t)^i*(1-first*t)^(6-i)*base",
        shared_native_moments="t^6 * sum(weight*binom(r-shift,a)*binom(n-r,b))",
        t_support=[0,F(1,first)],scientific_role="graph and coface block with exposed incidence ports",
        full_incidence_relaxation_included=False,all_ambient_dimensions_on_this_parity=True)
    return conic.model(all_names,blocks,list(eqs.values()),dict(first=first,parity=first%2,
                       component_moments_shared=True,degree=DEGREE)),descriptor


def _at(row,n,first):
    p=F(first,n)
    return sum(c*comb(DEGREE,int(x[1]))*p**int(x[1])*(1-p)**(DEGREE-int(x[1]))
               for x,c in row.items())


def local_checks():
    comparisons = 0
    for g,(s,lo,fixed) in GROUPS.items():
        label = g.split("_",1)[1]
        aff = g.startswith("ideal")
        kind = ("C" if aff else "A") if label=="path" else label[0]
        ranks = (fixed,) if fixed is not None else (lo,lo+1,lo+8,lo+12)
        for r in ranks:
            for d in range(2,7):
                result = Counter()
                for (h,a),c in _graph_host(g,d).items():
                    result[h] += c*comb(r-s,a)
                if +result != Counter(transport.copies(kind,r,aff,d)):
                    raise ValueError("Native graph coefficient specialization failed")
                comparisons += 1
    coface_checks = 0
    for first in (57,58):
        for n in (first,first+2,first+40):
            for d in range(2,7):
                if _at(_bern("x",dimension_polynomial(d),first),n,first)!=F(comb(n,d),n**6):
                    raise ValueError("Bernstein face normalization failed")
            actual = {"small_coface_pair":cofaces.pair_row(n,31+(n-first)//2),
                      "eight_facet_cube_count":cofaces.facet_row(n)}
            for label,table in _coface_poly(first).items():
                for original in actual[label]:
                    name,d = _raw(original)
                    if _at(_bern(name,table[name],first),n,first)!=F(comb(n,d),n**6)*actual[label][original]:
                        raise ValueError("Cofacet Bernstein polynomial changed the raw row")
                    coface_checks += 1
    higher_checks = 0
    for first in (57,58):
        tables = _coface_poly(first,True)
        if len(tables)!=6:
            raise ValueError("Incomplete higher-dimensional cofacet family")
        for n in range(first,first+14,2):
            for label,row in higher.aggregate_rows(n).items():
                p = int(label.rsplit("_",1)[1])
                table = tables[label]
                if set(table)!={_raw(v)[0] for v in row}:
                    raise ValueError("Incomplete higher-cofacet coordinate substitution")
                for v,c in row.items():
                    name,d = _raw(v)
                    if _at(_bern(name,table[name],first),n,first) != c*F(comb(n,d),n**p):
                        raise ValueError("Higher-cofacet Bernstein specialization disagrees")
                    higher_checks += 1
    for d in (4,5,6):
        for k in range(3,d+1):
            for branch in (True,False):
                row = _graph_supply(d,k,branch)
                for kind,r in (("A",57),("I",2),("D",4),("D",57),("E",6),("E",8)):
                    group = "finite_"+supply.group(kind,r)
                    s,_,fixed = GROUPS[group]
                    vals = {_moment(group,a,b):comb(r-s,a)*comb(57-r,b)
                            for a in range(DEGREE+1 if fixed is None else 1) for b in range(DEGREE+1-a)}
                    total = sum(c*vals.get(v,0) for v,c in row.items())
                    if total!=supply.evaluate(supply.coefficients(d,k,branch),57,kind,r):
                        raise ValueError("Shifted shared finite population changed the signed-axis row")
    models = {}
    for first in (57,58):
        model,_ = build(first)
        models[first]=dict(variables=len(model["variables"]),rows=len(model["blocks"]),equalities=len(model["equations"]))
    return dict(native_binomial_specializations=comparisons,coface_specializations=coface_checks,
                higher_cofacet_specializations=higher_checks,seven_cube_receipts=_seven_exclusions(),
                gram_and_signed_rows_share_native_population=True,parity_models=models)
