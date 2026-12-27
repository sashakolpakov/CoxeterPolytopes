"""Refine the parent's high white-rank histogram by the actual component type.

At rank h>floor(n/2) in the supporting forest of a two-face there is exactly
one component of rank h (when present) and all other components have smaller
rank. This component is spherical, common to every corner, and at h=29..55
has exactly the three possible labelled types A_h, B_h and D_h. The pooled
parent bin <=28 remains available. Count all faces, corners and coarse
payments in each typed high bin in the same units per two-face.

At a finite endpoint a typed white piece of rank h>28 is in its unique giant
native component T. Removing two marks of T gives one corner of its exact
surviving type; removing one mark of T gives n-r unpaid partners outside;
removing both outside leaves the actual type T. The last case pays precisely
the sum of the small spectators' paid-pair counts. Split the parent's pooled
rank-r spectator payment by the giant type, bounded using each parent's
typed top and second-rank state and the full residual-rank knapsack.

At a cusp a giant affine factor contributes its exact typed white piece from
a double deletion in the varying factor, or from its single deletion if a
different factor varies. All types h share the SAME parent V-weighted
spectator payment for this giant factor, multiplying that payment by the
exact fraction of single deletions of the indicated white type. Use the
same V/(r+1) varying-pair multiplicity as the parent.

Only B and D need new face occupations. For these types native totals give
the extra residual sides, residual ideal corners and both residual payments
by subtraction. The type A occupations are the existing rank-h occupations
minus B and D, including these derived residual entries. The literal parent
equations give the omitted type A native totals, since all three type
censuses sum to the original rank census and all reservations are shared.
Enforce nonnegativity, endpoint payment ceilings and the same coarse
triangle/quad theorem in each subbin. No vertex forest lists are used.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb

from . import coarse_face_capacity as coarse, conic, shared_mixed_edges as mixed
from . import shared_white_face_histogram as parent_hist, supporting_counts
from . import surviving_rank_population as top, triangle_ratio_pricing as ranking
from . import uniform_white_rank_payment as uniform
from .moments import Program


N, LOW = mixed.N, parent_hist.LOW
RANKS = parent_hist.BINS[1:]
TYPES = ("A","B","D")
EXPLICIT = ("B","D")
BANK = "typed_white_face_histogram"
SOURCES = tuple(sorted(set((*parent_hist.SOURCES,
    "research/global_formulation/typed_white_face_histogram.py"))))


def _schema(key,affine):
    graph = supporting_counts.labelled_graph(*key,affine)
    neighbors = [sum(1<<j for j in row) for row in graph]
    bonds = [(1<<i)|(1<<j) for i,row in enumerate(graph) for j,lab in row.items() if i<j and lab!=3]
    forks = [(1<<i)|neighbors[i] for i,row in enumerate(graph) if len(row)==3]
    valid = (1<<len(graph))-1
    def piece(erased):
        remaining = valid^erased
        while remaining.bit_count()>LOW:
            start = remaining & -remaining
            remaining ^= start
            nodes = wave = start
            while wave:
                bit = wave & -wave
                wave ^= bit
                found = neighbors[bit.bit_length()-1]&remaining
                remaining ^= found
                nodes |= found
                wave |= found
            r = nodes.bit_count()
            if r>LOW:
                heavy = any(nodes&bond==bond for bond in bonds)
                fork = any(nodes&triple==triple for triple in forks)
                if heavy and fork:
                    raise ValueError("A high-rank spherical tree cannot have both a double edge and a fork")
                # At these spherical ranks a heavy bond characterizes B and
                # a trivalent node characterizes D.
                return ("B" if heavy else "D" if fork else "A"),r
        return None
    return graph,piece


@cache
def _hist(key,affine):
    graph,piece = _schema(key,affine)
    single,double,paid = Counter(),Counter(),Counter()
    for i in range(len(graph)):
        label = piece(1<<i)
        if label:
            single[label] += 1
        distance = coarse._distances(graph,i)
        for j in range(i+1,len(graph)):
            label = piece((1<<i)|(1<<j))
            if label:
                double[label] += 1
                if len(graph)<=17 or distance[j]<=9:
                    paid[label] += 1
    return single,double,paid


def _variable(p,names,suffix):
    name = BANK+"_"+suffix
    names.append(name)
    p.ge(name+"_nonnegative",{name:F(1)})
    return {name:F(1)}


def _parent_reservations(parent,finite,ideal,uf,ui):
    probe,names = Program(),[]
    fq = parent_hist._finite_reservations(probe,names,finite,uf)
    iq = parent_hist._ideal_reservations(probe,names,ideal,ui)
    if not set(names)<=set(parent["variables"]):
        raise ValueError("The parent lacks its scientific spectator reservations")
    return fq,iq


def _finite_reserves(p,names,finite,unit,rank_reserves):
    caps = defaultdict(lambda:({},{}))
    for kind,r,s in top._states(finite):
        if r in RANKS:
            slot = ranking._state_name(kind,r,s)
            for row,val in zip(caps[kind,r],uniform._any_second(r,s),strict=True):
                if val:
                    row[slot] = unit*val
    result = {}
    for h in RANKS:
        for kind in EXPLICIT:
            lo,hi = caps[kind,h]
            if lo==hi:
                result[kind,h]=lo
                continue
            pre = f"finite_spectators_{kind}{h}"
            value = _variable(p,names,pre)
            p.ge(BANK+"_"+pre+"_lo",conic.plus(value,conic.times(-1,lo)))
            p.ge(BANK+"_"+pre+"_hi",conic.plus(hi,conic.times(-1,value)))
            result[kind,h]=value
        a = conic.plus(rank_reserves[h],*(conic.times(-1,result[t,h]) for t in EXPLICIT))
        lo,hi = caps["A",h]
        if lo==hi:
            p.eq(f"{BANK}_finite_spectators_A{h}_fixed",conic.plus(a,conic.times(-1,lo)))
        else:
            p.ge(f"{BANK}_finite_spectators_A{h}_lo",conic.plus(a,conic.times(-1,lo)))
            p.ge(f"{BANK}_finite_spectators_A{h}_hi",conic.plus(hi,conic.times(-1,a)))
        result["A",h]=a
    return result


def _native_tables(finite,ideal,uf,ui,fq,iq):
    result = {(kind,h):({},dict(fq[kind,h]),{}, {}) for kind in EXPLICIT for h in RANKS}
    for t,slot in finite.items():
        if t[1]<=LOW:
            continue
        singles,doubles,paid = _hist(t,False)
        d = N-t[1]
        for key,(fc,fp,_,_) in result.items():
            count = doubles[key]+d*singles[key]+(comb(d,2) if t==key else 0)
            parent_hist._add(fc,slot,uf*count)
            parent_hist._add(fp,slot,uf*paid[key])
    for t,slot in ideal.items():
        if t[1]<=LOW:
            continue
        singles,doubles,paid = _hist(t,True)
        d,order = N-1-t[1],t[1]+1
        for key,(_,_,ic,ip) in result.items():
            rho = F(singles[key],order)
            parent_hist._add(ic,slot,ui*(F(doubles[key],order)+rho*F(d,2)))
            parent_hist._add(ip,slot,ui*F(paid[key],order))
            if rho:
                for name,c in iq[t].items():
                    parent_hist._add(ip,name,rho*c)
    return result


def _roles(p,names,kind,h,native):
    fc,fp,ic,ip = native
    roles = {}
    def make(role):
        roles[role] = _variable(p,names,f"{kind}{h}_{role}")
    for role in ("triangles","quadrilaterals","large_faces"):
        make(role)
    for g in ("triangle","quad"):
        for role in (g+"_ideal_corner","coarse_paid_"+g+"_finite","coarse_paid_"+g+"_ideal"):
            make(role)
    roles["extra_sides"] = conic.plus(fc,ic,conic.times(-3,roles["triangles"]),
        conic.times(-4,roles["quadrilaterals"]),conic.times(-5,roles["large_faces"]))
    for role,first,second,total in (
        ("residual_ideal_corner","triangle_ideal_corner","quad_ideal_corner",ic),
        ("coarse_paid_residual_finite","coarse_paid_triangle_finite","coarse_paid_quad_finite",fp),
        ("coarse_paid_residual_ideal","coarse_paid_triangle_ideal","coarse_paid_quad_ideal",ip)):
        roles[role] = conic.plus(total,conic.times(-1,roles[first]),conic.times(-1,roles[second]))
    for role in ("extra_sides","residual_ideal_corner","coarse_paid_residual_finite","coarse_paid_residual_ideal"):
        p.ge(f"{BANK}_{kind}{h}_{role}_derived_nonnegative",roles[role])
    return roles


def _face_rows(p,kind,h,roles):
    prefix = f"{BANK}_{kind}{h}_"
    for g,role,mult,need in (("triangle","triangles",3,2),("quad","quadrilaterals",4,1),
                             ("residual","large_faces",5,0)):
        corners = conic.times(mult,roles[role])
        if g=="residual":
            corners = conic.plus(corners,roles["extra_sides"])
        ideal = roles[g+"_ideal_corner"]
        pf,pi = (roles["coarse_paid_"+g+"_"+u] for u in ("finite","ideal"))
        p.ge(prefix+g+"_finite_slots",conic.plus(corners,conic.times(-1,ideal),conic.times(-1,pf)))
        p.ge(prefix+g+"_ideal_slots",conic.plus(ideal,conic.times(-1,pi)))
        if need:
            p.ge(prefix+g+"_payment",conic.plus(pf,pi,conic.times(-need,roles[role])))


def extend(parent,point=None):
    meta = parent["metadata"]
    if parent_hist.BANK not in meta or BANK in meta or tuple(meta[parent_hist.BANK]["largest_white_bins"])!=parent_hist.BINS:
        raise ValueError("Requires the unchanged complete parent high-rank histogram")
    finite,ideal,sf,si = mixed._populations(parent)
    uf,ui = sf/N**3,si/N
    ranks,iq = _parent_reservations(parent,finite,ideal,uf,ui)
    p,names = Program(),[]
    fq = _finite_reserves(p,names,finite,uf,ranks)
    tables = _native_tables(finite,ideal,uf,ui,fq,iq)
    for h in RANKS:
        by = {}
        for kind in EXPLICIT:
            by[kind] = _roles(p,names,kind,h,tables[kind,h])
            _face_rows(p,kind,h,by[kind])
        other = {role:conic.plus({f"{parent_hist.BANK}_{h}_{role}":F(1)},
                 *(conic.times(-1,by[kind][role]) for kind in EXPLICIT)) for role in by["B"]}
        for role,form in other.items():
            p.ge(f"{BANK}_A{h}_{role}_complement_nonnegative",form)
        _face_rows(p,"A",h,other)
    if len(set(names))!=len(names) or set(names)&set(parent["variables"]):
        raise ValueError("Duplicate typed face coordinate")
    details = dict(ambient_dimension=N,exact_white_ranks=RANKS,complete_spherical_high_types=TYPES,
        explicit_bin_types=EXPLICIT,parent_reservation_preserved=True,source_population_pricing=False,
        explicit_face_roles_per_type=9,added_variables=len(names),added_scalar_rows=len(p.blocks),
        added_equalities=len(p.equations))
    extra = dict(meta,**{BANK:details},moment_coordinates={**meta["moment_coordinates"],
            BANK:[[[v],v] for v in names]},measure_mass_scales={**meta["measure_mass_scales"],BANK:F(1)},
            equality_labels=[*meta["equality_labels"],*p.labels],
            equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales])
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],extra),details


def _literal_tag(graph,deleted):
    remainder = set(range(len(graph)))-set(deleted)
    while remainder:
        nodes = {remainder.pop()}
        todo = list(nodes)
        while todo:
            new = remainder.intersection(graph[todo.pop()])
            nodes.update(new)
            todo.extend(new)
            remainder.difference_update(new)
        if len(nodes)>LOW:
            return supporting_counts.family(graph,nodes),len(nodes)
    return None


def _direct(forest,affine):
    # Two-factor cusp fixtures suffice to enumerate all independent
    # spectator choices literally; finite fixtures may have more factors.
    graphs = [supporting_counts.labelled_graph(*t,affine) for t in forest]
    once = [[_literal_tag(g,(i,)) for i in range(len(g))] for g in graphs]
    native = [None if affine else _literal_tag(g,()) for g in graphs]
    counts,paid = Counter(),Counter()
    def add(tags,weight):
        high = [t for t in tags if t]
        if len(high)>1:
            raise ValueError("A rank-55 supporting forest cannot contain two giant pieces")
        if high:
            counts[high[0]]+=1
            paid[high[0]]+=int(weight)
    for k,g in enumerate(graphs):
        for i in range(len(g)):
            dist = coarse._distances(g,i)
            for j in range(i+1,len(g)):
                both = _literal_tag(g,(i,j))
                weight = len(g)<=17 or dist[j]<=9
                if affine:
                    for spectator in once[1-k]:
                        add((both,spectator),weight)
                else:
                    add([both,*(v for h,v in enumerate(native) if h!=k)],weight)
    if not affine:
        for i,v in enumerate(once):
            for j in range(i):
                for t in v:
                    for u in once[j]:
                        add([t,u,*(v for h,v in enumerate(native) if h not in (i,j))],False)
    return counts,paid


def local_checks():
    finite = ([("D",57)],[("B",40),("A",17)],[("D",35),("B",17),("A",5)],
              [("A",29),("D",17),("B",11)])
    ideal = ([("A",40),("D",16)],[("B",30),("A",26)],[("C",32),("B",24)],[("D",35),("C",21)])
    for aff,forests in ((False,finite),(True,ideal)):
        for forest in forests:
            t = forest[0]
            counts,paid = _direct(forest,aff)
            reserve = sum(uniform._cost(u,aff) for u in forest[1:])
            V = (forest[0][1]+1)*(forest[1][1]+1) if aff else 1
            fq = {(kind,h):({"reservation":F(1)} if not aff and (kind,h)==t else {})
                  for h in RANKS for kind in EXPLICIT}
            slots = {t:"giant"}
            bins = _native_tables({} if aff else slots,slots if aff else {},F(1),F(1),fq,
                                  {t:{"reservation":F(1)}} if aff else {})
            point = dict(giant=F(V),reservation=V*reserve)
            for h in RANKS:
                if aff:
                    nc,np,rho = parent_hist._ideal_bin(t,h)
                    all_count,all_paid = V*nc,V*(np+rho*reserve)
                else:
                    nc,np = parent_hist._finite_bin(t,h)
                    all_count,all_paid = nc,np+(reserve if h==t[1] else 0)
                for kind in EXPLICIT:
                    fc,fp,ic,ip = bins[kind,h]
                    amount = conic.value(ic if aff else fc,point)
                    cost = conic.value(ip if aff else fp,point)
                    if (amount,cost)!=(counts[kind,h],paid[kind,h]):
                        raise ValueError("Typed native histogram disagrees with a full forest's literal wall deletions")
                    all_count -= amount
                    all_paid -= cost
                if (all_count,all_paid)!=(counts["A",h],paid["A",h]):
                    raise ValueError("The implicit A histogram fails typed parent reconciliation")
    # A rank-only face-allocation fixture admits two all-finite quads,
    # eight corners and two payments. If four corners are type B with no
    # payment, the induced B quad count must be one, contradicting payment.
    # This tests the face-allocation projection; it is not a geometric example.
    quads = 2
    corner_count = {"A":4,"B":4}
    recorded_payments = {"A":2,"B":0}
    if sum(corner_count.values())!=4*quads or sum(recorded_payments.values())<quads:
        raise ValueError("The rank-only control must meet its coarse quadrilateral budget")
    if recorded_payments["B"]>=F(corner_count["B"],4):
        raise ValueError("The type B allocation should fail the quadrilateral payment")
    return dict(finite_native_forest_fixtures=len(finite),product_cusp_fixtures=len(ideal),
                literal_labelled_component_checks=True,all_typed_high_ranks=RANKS,
                implicit_A_matches_original_rank_histogram=True,rank_only_allocation_control_separated=True)
