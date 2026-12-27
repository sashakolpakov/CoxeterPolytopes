"""One centre, one square matrix and shared wall marginals. All data homogeneous."""
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import gzip
import hashlib

from . import conic
from .compact_distances import Model, Row, O, Z, root

DESCRIPTION = "research/global_formulation/compact_wall_flow.md"
GRID = 1 << 18
ROOT = Path(__file__).resolve().parents[2]


def out(x, upper, step=GRID):
    return Q(-((-x*step)//1) if upper else x*step//1, step)


def span(x, y, scale):
    # Outward bounds, including the error in reading a positive control.
    assert 0 <= x <= y <= scale
    return (max(Z, out(Q(x, scale), False)-1/Q(GRID)),
            min(O, out(Q(y, scale), True)+1/Q(GRID)))


def members(mask, n):
    return [i for i in range(n) if mask & (1 << i)]


def read_table(record, n):
    packed = (ROOT/record["path"]).read_bytes()
    assert hashlib.sha256(packed).hexdigest() == record["sha256"]
    src = gzip.decompress(packed)
    assert hashlib.sha256(src).hexdigest() == record["raw_sha256"]
    lines = iter(src.splitlines())
    def row():
        return tuple(map(int, next(lines).split()))
    dim, floor, scale = row()
    assert dim == n and scale == 1<<36
    b = Q(floor, scale)
    assert b == Q((9442 if n==8 else 9917 if n==9 else 9979)*scale//10000, scale)
    def intervals():
        a = row()
        assert len(a) == 2*n
        return list(zip(a[::2],a[1::2]))
    gram = [intervals() for _ in range(n)]
    C = [[(max(Z,Q(x,scale)), Q(y,scale)) for x,y in r] for r in gram]
    assert all(0<=l<=h for r in C for l,h in r)
    dim, = row()
    assert dim == record["active"]
    # The partition can forget a contact. It never splits the membership
    # mask of an opposite, including when several edges end on one wall.
    groups, data, reference = {}, {}, {}
    small = {}
    for _ in range(dim):
        k, mask, contacts, dotted, known = row()
        assert 0 < mask < 1<<n and 0<contacts<1<<n and k not in groups
        assert dotted in (0,1) and (not dotted or mask.bit_count()==1)
        g = mask,dotted
        groups[k] = g
        bounds = intervals()+intervals()+intervals()
        if g not in data:
            data[g] = bounds
        else:
            data[g] = [(min(a,x),max(b,y)) for (a,b),(x,y) in zip(data[g],bounds,strict=True)]
        small[k] = frozenset(row())
        if known>=0:
            assert n==8
            reference.setdefault(known, []).append(k)
    assert next(lines, None) is None
    edges = defaultdict(set)
    # The cap at one end may have been updated when the reverse
    # direction was last visited. Both tests are necessary, even if
    # one enclosure was sharper. Retain their intersection.
    forward=0
    mutual=0
    for k, ids in small.items():
        for j in ids:
            assert j in small and not (groups[k][0]&groups[j][0])
            forward+=k<j
            if k in small[j]:
                mutual+=k<j
                edges[groups[k]].add(groups[j])
    assert forward==record["pairs"]
    actual = set()
    if n==8:
        assert set(reference)=={0,1,2}
        from itertools import product, combinations
        selected = next(s for s in product(*reference.values())
                        if all(x in small[y] and y in small[x] for x,y in combinations(s,2)))
        actual = {groups[k] for k in selected}
        assert sum(mask for mask,_ in actual)==(1<<n)-1
    tables = {g: [span(x,y,scale) for x,y in r] for g,r in data.items()}
    return b,C,tables,edges,actual,mutual


def dot(a,x):
    return sum((s*t for s,t in zip(a,x,strict=True) if s),Row())


def frame(p, code, record, psd, example=None):
    """Linear image of each possible marked vertex. No profile is selected."""
    n=p.n
    b,C,table,edges,actual,mutual = read_table(record,n)
    tag = "flow_"+code.replace(":","_")+"_"
    nodes=range(n)
    groups=sorted(table)
    partition=[[g for g in groups if g[0] & (1<<j)] for j in nodes]
    stats=dict(classes=len(groups),unions=0,mutual_pairs=mutual)
    point={}
    def var(name,x=None):
        v=p.var(tag+name)
        if example is not None:
            point[tag+name]=Q(x)
        return v
    def ge(name,row):
        if row:
            p.ge(tag+name,row)
    def eq(name,row):
        if row:
            p.zero(tag+name,row)
    lo,hi=[],[]
    for i in nodes:
        a,c=C[i][i]
        assert a>0
        lo.append([out(x/root(c,True),False) for x,_ in C[i]])
        hi.append([out(y/root(a),True) for _,y in C[i]])
    # In a control, only the materialized rational test point is rounded.
    h=example[0] if example else [Z]*n
    exact_e=sum((C[i][j][0]+C[i][j][1])*h[i]*h[j]/2 for i in nodes for j in nodes)
    mass=var("mass",1)
    energy=var("energy",exact_e)
    f=[var("height_"+str(i),h[i]) for i in nodes]
    moment=[[var("square_"+str(min(i,j))+"_"+str(max(i,j)),h[i]*h[j])
             for j in nodes] for i in nodes]
    ge("positive",mass)
    ge("radius",energy-b*mass)
    ge("budget",mass-energy)
    ge("trace_lower",energy-sum((out(C[i][j][0],False)*moment[i][j]
                                 for i in nodes for j in nodes),Row()))
    ge("trace_upper",sum((out(C[i][j][1],True)*moment[i][j]
                          for i in nodes for j in nodes),Row())-energy)
    for i in nodes:
        for j in range(i+1):
            ge(f"sign_{i}_{j}",moment[i][j])
        for u in (Q(1,8),Q(1,4),Q(1,2)):
            ge(f"square_at_{i}_{int(u*8)}",moment[i][i]-2*u*f[i]+u*u*mass)
    if psd:
        p.psd(tag+"centre",[[mass,*f]]+[[f[i],*moment[i]] for i in nodes])
    cells={}
    for g in groups:
        mask,dotted=g
        prefix=f"wall_{mask}_{dotted}_"
        flag=int(g in actual)
        m=var(prefix+"mass",flag)
        z=[var(prefix+"height_"+str(i),flag*h[i]) for i in nodes]
        cells[g]=m,z
        ge(prefix+"positive",m)
        for i in nodes:
            l,u=table[g][i]
            ge(prefix+"left_"+str(i),z[i]-l*m)
            ge(prefix+"right_"+str(i),u*m-z[i])
            l,u=table[g][n+i]
            if l:
                ge(prefix+"min_"+str(i),dot(hi[i],z)-l*m)
            if u<1:
                ge(prefix+"max_"+str(i),u*m-dot(lo[i],z))
    T=[]
    for j in nodes:
        part=partition[j]
        eq(f"total_{j}",mass-sum((cells[g][0] for g in part),Row()))
        for i in nodes:
            eq(f"same_{j}_{i}",f[i]-sum((cells[g][1][i] for g in part),Row()))
        # A second edge must admit the very same wall or some compatible
        # wall. Sum the per-axis marginal of the compatible alternatives.
        for g in groups:
            if g in part:
                continue
            meets=edges[g].intersection(part)
            if len(meets)==len(part):
                continue
            balance=sum((cells[t][0] for t in sorted(meets)),Row())-cells[g][0]
            ge(f"support_{g[0]}_{g[1]}_{j}",balance)
            stats["unions"]+=1
        tangent=var(f"time_{j}",example[1][j] if example else 0)
        T.append(tangent)
        ge(f"step_min_{j}",tangent-sum((table[g][2*n+j][0]*cells[g][0] for g in part),Row()))
        ge(f"step_max_{j}",sum((table[g][2*n+j][1]*cells[g][0] for g in part),Row())-tangent)
        ge(f"inside_{j}",tangent-dot(lo[j],f))
        for k in (4,6,7):
            q=Q(k,8)
            ge(f"half_{j}_{k}",2*(1-q*q)*dot(hi[j],f)+4*q**3*mass-(1+q*q)**2*tangent)
        for i in nodes:
            # Integral f_i X_i is a linear form on this ONE square matrix.
            # Each edge partition gives a different valid bound for it.
            left=sum((table[g][n+i][0]*cells[g][1][i] for g in part),Row())
            right=sum((table[g][n+i][1]*cells[g][1][i] for g in part),Row())
            ge(f"energy_low_{j}_{i}",dot(hi[i],moment[i])-left)
            ge(f"energy_high_{j}_{i}",right-dot(lo[i],moment[i]))
        # A common square cannot exceed the average of its cell chords.
        upper=Row()
        sq=Row()
        for g in part:
            l,u=table[g][n+j]
            m,z=cells[g]
            upper+=(l+u)*dot(hi[j],z)-l*u*m
            l,u=table[g][j]
            sq+=(l+u)*z[j]-l*u*m
        ge(f"chord_{j}",upper-sum((lo[j][i]*dot(lo[j],moment[i]) for i in nodes),Row()))
        ge(f"normal_chord_{j}",sq-moment[j][j])
    return dict(m=mass,e=energy,f=f,t=T,lo=lo,hi=hi,cells=cells,point=point,stats=stats)


def components(name):
    main,_,side=name.partition(":")
    r=int(main[1:])
    order=list(range(r))
    if main[0]=="E":
        order[:r-3]=reversed(order[:r-3])
    yield main, list(enumerate(order))
    if side:
        kind={"1":"A1","3":"A2","4":"B2"}.get(side,"I2")
        yield kind, [(r+i,i) for i in range(int(kind[1:]))]


def build(parent,n,psd,records):
    p=Model(n)
    for k in parent["variables"]:
        p.var(k)
    p.B=list(parent["blocks"])
    p.eq=list(parent["equations"])
    p.measure={k:list(v) for k,v in parent["metadata"]["moment_coordinates"].items()}
    p.labels=list(parent["metadata"]["equality_labels"])
    old=len(p.B),len(p.eq),len(p.V)
    sums=defaultdict(Row)
    counts=defaultdict(Row)
    bins=defaultdict(Row)
    tags={}
    mass=Row()
    deficit=Row()
    for name,rec in sorted(records.items()):
        a=frame(p,name,rec,psd)
        tags[name]=a["stats"]
        mass+=a["m"]
        deficit+=a["m"]-a["e"]
        main=name.partition(":")[0]
        rank=n-int(main[1:])
        bins[rank]+=a["m"]
        for kind,order in components(name):
            counts[kind]+=a["m"]
            for i,j in order:
                t=f"{kind}_{j}"
                sums["T_"+t,"low"]+=a["t"][i]
                sums["T_"+t,"high"]+=a["t"][i]
                sums["X_"+t,"low"]+=dot(a["lo"][i],a["f"])
                sums["X_"+t,"high"]+=dot(a["hi"][i],a["f"])
                for k,l in order:
                    if j>=l:
                        continue
                    pair="distinct_"+t+"_"+str(l)
                    common=sum((m for (mask,_),(m,z) in a["cells"].items()
                                if mask&(1<<i) and mask&(1<<k)),Row())
                    sums[pair,"low"]+=a["m"]-common
                    sums[pair,"high"]+=a["m"]-common
    p.ge("flow_unit",1-mass)
    for r,m in bins.items():
        p.ge(f"flow_rank_{r}",p.V[f"bin_0_{r}"]-m)
    for k,m in counts.items():
        p.ge("flow_component_"+k,p.V["N_"+k]-m)
    for label,sign in sorted(sums):
        name=label.split("_")[1]
        if sign=="low":
            row=p.V[label]-sums[label,sign]
        else:
            row=sums[label,sign]-p.V[label]+p.V["N_"+name]-counts[name]
        p.ge("flow_link_"+sign+"_"+label,row)
    gap=1-sum((p.V[k] for k in parent["variables"] if k.startswith("E_")),Row())
    p.zero("flow_exact_deficit",deficit-gap)
    P=p.export(parent["metadata"]["uniform_strengthening_level"]+2)
    P["metadata"]["actual_polytope_lift"]=DESCRIPTION
    return P,dict(frames=tags,classes=sum(t["classes"] for t in tags.values()),
                  support=sum(t["unions"] for t in tags.values()),
                  new_rows=len(p.B)-old[0],new_equalities=len(p.eq)-old[1],
                  new_variables=len(p.V)-old[2])
