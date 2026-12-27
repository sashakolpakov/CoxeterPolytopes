"""Joint finite-vertex rank populations for the finite-eight cross coupons.

For a rank-n spherical forest let s be the total rank of all components
of ranks 1..5. A large target type t with p_t eligible nodes contributes
p_t*s*m_t/2 to the (unordered) cross coupons, where m_t counts occurrences
of that type. The source local-cover model has one expression for each
s*m_t, including its missing-product coordinate where needed.

Order the components of each actual forest in three groups. First place
the small components on a rank-increasing path; its exit rank is s.
Next place the target components on a rank-increasing path keeping s
fixed. Each traversal of target t has both occupation one and weighted
occupation s. Finally place all other components on a shared path in
decreasing remaining rank. Small/ordinary ranks need only their total
marginal at each rank; the old individual type counts determine their
split. Targets of the same rank have separate marginal occupations at
each s. A path has mass one divided by the total number of two-faces.

The resulting projection onto first type counts and the nine moments
s*m_t is exact for mixtures of entire integer rank-n forests. Indeed,
the three-phase network is acyclic and every nonnegative flow decomposes
into source-to-sink paths. Color same-rank target edges in each s cohort
in the prescribed proportions. Color small and ordinary edges at each
rank using their type proportions. Splitting the path measure realizes
these color marginals and preserves s on each target occurrence. This
assertion concerns the joint projection just described. The old separate
second moments within an aggregate and polytope realizability require
their own constraints.

All new flows use physical finite-vertex counts per two-face. The parent
first type slots need finite_scale/n^3, its vertex mass finite_scale/n^4,
and its raw two-counter slots finite_scale/n^2. Its missing-product
slots already have physical units. States with ordinary remainder 1..5
cannot terminate because ordinary ranks start at 6. Terminal ordinary
steps and exits from the small and target stages are eliminated by
conservation. Every spherical type and every attainable remaining rank
are included without enumerating forests.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F

from . import conic, quad_local_cover as cover, shared_mixed_edges
from .moments import Program


N = cover.N
BANK = "coupon_rank_population"
SOURCES = (*cover.SOURCES, "research/global_formulation/quad_local_cover.py",
           "research/global_formulation/finite_rank_packing.py")


def _products(parent, finite, scale):
    meta = parent["metadata"]
    registry = meta["moment_coordinates"][shared_mixed_edges.FINITE]
    slots = {tuple(sorted(m)):slot for m,slot in registry}
    result = {}
    for t in sorted(finite):
        if not cover._coupon_nodes(*t):
            continue
        terms, missing = {}, False
        for k,r in sorted(finite):
            if r>5:
                continue
            key = tuple(sorted((f"u_{t[0]}{t[1]}",f"u_{k}{r}")))
            if key in slots:
                terms[slots[key]] = r*scale/N**2
            else:
                missing = True
        if missing:
            terms[f"local_cover_unrepresented_small_marks_at_{t[0]}{t[1]}"] = F(1)
        result[t] = terms
    # Restore the original coupon supply from the actual parent equality.
    labels = meta["equality_labels"]
    position = labels.index("local_cover_coupon_marginal")
    row = parent["equations"][position]
    face_slots = {f"local_cover_{g}_coupon":1 for g in cover.coarse.GROUPS}
    coefficient = F(row["local_cover_quad_coupon"])
    if coefficient <= 0:
        raise ValueError("The local cover coupon marginal changed sign")
    parent_supply = conic.plus(face_slots,conic.times(-1/coefficient,row))
    weighted = conic.plus(*(conic.times(F(cover._coupon_nodes(*t),2),v) for t,v in result.items()))
    if weighted!=parent_supply:
        raise ValueError("Target products do not recover the exact registered parent coupon supply")
    return result, slots[()]


def _can_finish(remaining):
    return remaining == 0 or remaining >= 6


def extend(parent):
    meta = parent["metadata"]
    if cover.BANK not in meta["moment_coordinates"] or BANK in meta["moment_coordinates"]:
        raise ValueError("Expected the complete finite-eight/ideal-five coupon model")
    finite,_,scale,_ = shared_mixed_edges._populations(parent)
    products, mass = _products(parent,finite,scale)
    types = defaultdict(list)
    for kind,r in products:
        types[r].append(kind)
    ordinary = defaultdict(dict)
    for t,slot in finite.items():
        if t not in products:
            ordinary[t[1]][slot] = scale/N**3

    program, names = Program(), []
    def arc(name):
        names.append(name)
        expr = conic.form(**{name:1})
        program.ge(name+"_nonnegative",expr)
        return expr
    def change(bank,key,delta,sign=1):
        bank[key] = conic.plus(bank.get(key,{}),conic.times(sign,delta))

    small_balance = {0:{mass:scale/N**4}}
    occupation = {}
    for q in range(N):
        for r in range(1,min(5,N-q)+1):
            flow = arc(f"coupon_small_{q}_{r}")
            change(small_balance,q,flow,-1)
            change(small_balance,q+r,flow)
            change(occupation,r,flow)

    suffix = {}
    counts, weighted_counts = {}, {}
    state_count = 0
    for s in range(N+1):
        if not _can_finish(N-s):
            program.eq(f"coupon_small_continue_{s}",small_balance[s])
            continue
        balance = {0:small_balance[s]}
        by_rank = {}
        for used in range(N-s+1):
            if used not in balance:
                continue
            state_count += 1
            for r in types:
                after = N-s-used-r
                if not _can_finish(after):
                    continue
                flow = arc(f"coupon_target_{s}_{used}_{r}")
                change(balance,used,flow,-1)
                change(balance,used+r,flow)
                change(by_rank,r,flow)
            remain = balance[used]
            program.ge(f"coupon_end_targets_{s}_{used}",remain)
            change(suffix,N-s-used,remain)
        for r,total in by_rank.items():
            remaining = total
            for kind in types[r][:-1]:
                amount = arc(f"coupon_target_type_{s}_{kind}{r}")
                remaining = conic.plus(remaining,conic.times(-1,amount))
                change(counts,(kind,r),amount)
                change(weighted_counts,(kind,r),amount,s)
            if len(types[r])>1:
                program.ge(f"coupon_target_last_type_{s}_{r}",remaining)
            last = (types[r][-1],r)
            change(counts,last,remaining)
            change(weighted_counts,last,remaining,s)

    # A remaining rank q may end with one rank-q ordinary component for
    # every q>=6. Its mass is the balance left after every nonterminal arc.
    for q in range(N,5,-1):
        for r in range(6,q-5):
            flow = arc(f"coupon_ordinary_{q}_{r}")
            change(suffix,q,flow,-1)
            change(suffix,q-r,flow)
            change(occupation,r,flow)
        final = suffix[q]
        program.ge(f"coupon_end_ordinary_{q}",final)
        change(occupation,q,final)
    for r,pop in ordinary.items():
        program.eq(f"coupon_all_nontargets_rank_{r}",conic.plus(occupation[r],conic.times(-1,pop)))
    for t in products:
        kind,r = t
        program.eq(f"coupon_target_population_{kind}{r}",conic.plus(counts[t],{finite[t]:-scale/N**3}))
        program.eq(f"coupon_target_small_product_{kind}{r}",
                   conic.plus(weighted_counts[t],conic.times(-1,products[t])))

    details = dict(dimension=N, target_types=[k+str(r) for k,r in products],
                   target_states=state_count, small_ranks=[1,5], matched_ordinary_ranks=len(ordinary),
                   added_coordinates=len(names), added_equalities=len(program.equations),
                   added_scalar_rows=len(program.blocks), units="vertices per two-face",
                   complete_joint_type_counts_and_small_rank_times_target_counts=True,
                   proof="research/global_formulation/coupon_rank_population.py")
    updated = dict(meta,moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in names]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
        equality_labels=[*meta["equality_labels"],*program.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*program.equality_scales],
        coupon_rank_population=details)
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*program.blocks],
                       [*parent["equations"],*program.equations],updated),details


def _fixture():
    base = shared_mixed_edges._fixture()
    finite,_,sf,_ = shared_mixed_edges._populations(base)
    meta = base["metadata"]
    registry = [[[], "fixture_F_mass"]]
    for k,r in sorted(finite):
        if cover._coupon_nodes(k,r):
            for other,s in sorted(finite):
                if s<=5 and ((k,r)!=("D",16) or s==1):
                    key = sorted((f"u_{k}{r}",f"u_{other}{s}"))
                    registry.append([key,"pair_"+"_".join(key)])
    meta["moment_coordinates"][shared_mixed_edges.FINITE] = registry
    p,extra = Program(),[]
    def missing(name):
        extra.append(name)
        return conic.form(**{name:1})
    supply = cover._coupons(base,finite,sf,missing,p)
    face = {f"local_cover_{g}_coupon":1 for g in cover.coarse.GROUPS}
    p.eq("local_cover_coupon_marginal",conic.plus(face,conic.times(-1,supply)))
    return conic.model([*base["variables"],*(v for _,v in registry),*extra,*face],p.blocks,p.equations,
        dict(meta,equality_labels=p.labels,equality_positive_divisors=p.equality_scales,
             moment_coordinates={**meta["moment_coordinates"],cover.BANK:[]}))


def _actual(child, parent, forest):
    finite,_,sf,_ = shared_mixed_edges._populations(parent)
    if sum(r for _,r in forest)!=N:
        raise ValueError("Wrong rank in coupon fixture")
    values = dict.fromkeys(child["variables"],F(0))
    counts = Counter(forest)
    values["fixture_F_mass"] = N**4/sf
    for t,count in counts.items():
        values[finite[t]] = count*N**3/sf
    s = sum(r for _,r in forest if r<=5)
    for t in finite:
        p = cover._coupon_nodes(*t)
        if not p:
            continue
        values["local_cover_quad_coupon"] += F(p*s*counts[t],2)
        for b in finite:
            if b[1]>5:
                continue
            key = sorted((f"u_{t[0]}{t[1]}",f"u_{b[0]}{b[1]}"))
            name = "pair_"+"_".join(key)
            if name in values:
                values[name] = counts[t]*counts[b]*N**2/sf
            else:
                values[f"local_cover_unrepresented_small_marks_at_{t[0]}{t[1]}"] += b[1]*counts[b]*counts[t]
    q = 0
    for _,r in forest:
        if r<=5:
            values[f"coupon_small_{q}_{r}"] += 1
            q += r
    used = 0
    for k,r in forest:
        if cover._coupon_nodes(k,r):
            values[f"coupon_target_{s}_{used}_{r}"] += 1
            chosen = f"coupon_target_type_{s}_{k}{r}"
            if chosen in values:
                values[chosen] += 1
            used += r
    q = N-s-used
    for k,r in forest:
        if r>5 and not cover._coupon_nodes(k,r):
            if q!=r:
                values[f"coupon_ordinary_{q}_{r}"] += 1
            q -= r
    if q:
        raise ValueError("Fixture path did not reach its sink")
    return values


def local_checks():
    parent = _fixture()
    child,details = extend(parent)
    forests = ((("A",57),), (("A",1),)*57, (("D",16),)*3+(("A",3),)*3,
               (("D",13),("A",13),("D",11),("A",17),("A",3)),
               (("A",13),("D",13),("A",1),("A",30)),
               (("A",5),)*4+(("B",7),("A",30)),
               (("D",16),("A",1),("A",3),("A",3),("E",8),("A",26)))
    for forest in forests:
        values = _actual(child,parent,forest)
        conic.check_point(child,values)
    # Three D16 and three A3 at s=9 give 27 small marks per tagged
    # occurrence sum (81/2 coupons). Changing just the product must fail
    # the stage-weighted D16 marginal even if the old coupon is adjusted.
    bad = _actual(child,parent,forests[2])
    bad["local_cover_unrepresented_small_marks_at_D16"] += 1
    bad["local_cover_quad_coupon"] += F(3,2)
    labels = child["metadata"]["equality_labels"]
    eq = child["equations"][labels.index("coupon_target_small_product_D16")]
    if conic.value(eq,bad)==0:
        raise ValueError("Altering a joint product escaped its cohort balance")
    return dict(complete_ranks=N, target_states=details["target_states"],
        checked_full_rank_forests=len(forests), repeated_factors_and_whole_vertex_units_checked=True,
        corrupted_cross_product_rejected=True, original_coupon_marginal_reconstructed=True)
