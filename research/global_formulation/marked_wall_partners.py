"""Ordered partners of each component occurrence in the marked-wall census.

In dimension 57 let X_U count factors of type U in a finite vertex forest
(total rank R=57) or a cusp product (R=56). P_UV integrates
X_U*(X_V-delta_UV) per two-face, with the additional product weight
V=prod(r_i+1) at a cusp. P_UV=P_VU, including the diagonal ordered count.
The exact identity sum_V r_V P_UV=(R-r_U) times the physical population
of U holds for every partition. A raw second type moment integrates
(X_U/57)*(X_V/57) against the parent's scaled measure. Thus a represented
entry is unit*57*second - delta_UV*unit*first; all other possible entries
get one shared variable per unordered type pair. Every pair with r_U+r_V>R
vanishes even when the parent has supplied a second-moment coordinate.

For a fixed U, the named spectator supply of each payment is sum_V p_V P_UV
at finite vertices, or sum_V p_V/(r_V+1) P_UV at cusps. p_V counts native
unordered pairs paying a regular unit or a coarse-minus-regular unit.
The same spectator supply appears in every white-rank bin. White-histogram
tables are exact wall counts before dividing by 55. The calculations in
marked_support_census derive and check the full product multiplicities.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, prod

from . import conic, marked_support_census as census, shared_mixed_edges as mixed
from .moments import Program

N,WHITE = mixed.N,mixed.N-2
SOURCE = "research/global_formulation/marked_wall_partners.py"
SOURCES = tuple(sorted(set((*census.SOURCES,"research/global_formulation/moments.py",SOURCE))))
ZERO,ONE = F(0),F(1)
ROLES = ("regular","loss")
KEYS = ("finite","ideal","finite_regular","ideal_regular","finite_loss","ideal_loss")


def _tag(t):
    return f"{t[0]}{t[1]}"


def _pair_name(side,t,v):
    return f"marked_wall_partners_{side}_P_{_tag(t)}_{_tag(v)}"


def _budget_name(side,t,role):
    return f"marked_wall_partners_{side}_{_tag(t)}_{role}_spectators"


def _moment_key(t,v):
    return tuple(sorted(("u_"+_tag(t),"u_"+_tag(v))))


def _add(form,key,value):
    if value:
        form[key] = form.get(key,ZERO)+value
        if not form[key]:
            del form[key]


def _axpy(form,scalar,other):
    if scalar:
        for key,val in other.items():
            _add(form,key,scalar*val)


def _pair_table(p,names,side,pop,seconds,unit,rank,nonnegative):
    tables = {t:census.native(t,side=="ideal") for t in pop}
    terms = {t:{"rank":{},**{role:{} for role in ROLES}} for t in pop}
    costs = {}
    for t,table in tables.items():
        d = table.order if side=="ideal" else 1
        costs[t] = dict(regular=F(table.regular_count,d),loss=F(table.coarse_count-table.regular_count,d))
    known=unknown=impossible=zero_known=ordered=0
    for t,v in combinations_with_replacement(sorted(pop),2):
        slot = seconds.get(_moment_key(t,v))
        represented = slot is not None
        pair = {}
        if represented:
            _add(pair,slot,unit*N)
            if t==v:
                _add(pair,pop[t],-unit)
        label = _pair_name(side,t,v)
        if t[1]+v[1]>rank:
            impossible += 1
            if represented:
                p.eq(label+"_impossible",pair)
                zero_known += 1
            continue
        if represented:
            known += 1
        else:
            pair = {label:ONE}
            names.append(label)
            unknown += 1
        # Existing positive scalar singleton constraints already certify
        # an off-diagonal raw second moment whenever they are present.
        if not (len(pair)==1 and next(iter(pair)) in nonnegative and next(iter(pair.values()))>0):
            p.ge(label+"_nonnegative",pair)
        oriented = ((t,v),) if t==v else ((t,v),(v,t))
        for a,b in oriented:
            ordered += 1
            _axpy(terms[a]["rank"],b[1],pair)
            for role in ROLES:
                _axpy(terms[a][role],costs[b][role],pair)
    budget = {t:{} for t in pop}
    reservations = 0
    for t,forms in terms.items():
        _add(forms["rank"],pop[t],-(rank-t[1])*unit)
        p.eq(f"marked_wall_partners_{side}_{_tag(t)}_rank",forms["rank"])
        for role in ROLES:
            if not forms[role]:
                budget[t][role] = {}
                continue
            name = _budget_name(side,t,role)
            names.append(name)
            budget[t][role] = {name:ONE}
            # The equation is a positive linear combination of factorial
            # counts. Its implied nonnegativity requires no further row.
            p.eq(name+"_definition",conic.plus(budget[t][role],conic.times(-ONE,forms[role])))
            reservations += 1
    return tables,budget,dict(complete_types=len(pop),represented_feasible=known,
        latent_unordered_pairs=unknown,ordered_feasible_including_diagonal=ordered,
        impossible_unordered_pairs=impossible,represented_impossible_fixed_zero=zero_known,
        named_spectator_reservations=reservations)


def _histograms(totals,side,pop,tables,budget,unit):
    ideal = side=="ideal"
    for t,slot in pop.items():
        r,m = t[1],tables[t].order
        c = tables[t]
        total = ZERO
        for h in range(1,N+1):
            if ideal:
                own = F(c.double[h],m)+F((N-1-r)*c.single[h],2*m)
                scale = F(c.single[h],m)
            else:
                outside = N-r
                own = F(c.double[h]+outside*c.single[h]+comb(outside,2)*c.intact[h])
                scale = F(c.intact[h])
            total += own
            if h>WHITE:
                # Paid native pairs have no own mass above the white rank.
                # Tall intact/singly-deleted spectators can occur here only
                # if no paying partner can coexist (as checked below).
                if own or c.coarse[h] or c.regular[h] or (scale and any(budget[t].values())):
                    raise ValueError("Native source or spectator mass exceeds the full white rank")
                continue
            row = totals[h]
            _add(row[side],slot,unit*own/WHITE)
            own_regular = c.regular[h]
            own_loss = c.coarse[h]-c.regular[h]
            for role,amount in (("regular",own_regular),("loss",own_loss)):
                dest = row[side+"_"+role]
                _add(dest,slot,unit*F(amount,WHITE*(m if ideal else 1)))
                _axpy(dest,scale/WHITE,budget[t][role])
        expected = F(r*WHITE,2) if ideal else F(r*(N-1)*WHITE,2)
        if total!=expected:
            raise ValueError("The full-rank native all-corner mass changed")


def native_totals(parent,p,names):
    """Append both full factorial tables and return (rank-indexed affine forms, statistics)."""
    finite,ideal,sf,si = mixed._populations(parent)
    registry = parent["metadata"]["moment_coordinates"]
    old_names = set(parent["variables"])
    nonnegative = set()
    for b in parent["blocks"]:
        block = b["entries"]
        if len(block)==1 and len(block[0])==1 and len(block[0][0])==1:
            v,c = next(iter(block[0][0].items()))
            if v and c>0:
                nonnegative.add(v)
    totals = {h:{k:{} for k in KEYS} for h in range(1,WHITE+1)}
    stats = {}
    before = len(names)
    occupied = old_names | set(names)
    for side,pop,unit,rank in (("finite",finite,sf/N**3,N),("ideal",ideal,si/N,N-1)):
        measure = mixed.FINITE if side=="finite" else mixed.IDEAL
        second = {tuple(sorted(mon)):v for mon,v in registry[measure]
                  if len(mon)==2 and all(a.startswith("u_") for a in mon)}
        if not set(second.values())<=old_names:
            raise ValueError("A second type moment uses an unregistered variable")
        tables,budget,stats[side] = _pair_table(p,names,side,pop,second,unit,rank,nonnegative)
        _histograms(totals,side,pop,tables,budget,unit)
    added = names[before:]
    if occupied.intersection(added) or len(set(added))!=len(added):
        raise ValueError("Repeated marked-partner coordinate")
    return totals,stats


def _fixture_side(side,forest,full_type):
    ideal = side=="ideal"
    d = N-1 if ideal else N
    types = sorted(set(forest)|{full_type})
    pop = {t:"fixture_first_"+_tag(t) for t in types}
    repeated = next(t for t,n in Counter(forest).items() if n==2)
    big = next(t for t in forest if t!=repeated)
    # Deliberately alternate which feasible diagonal/cross is represented.
    # Each impossible diagonal is tested also at X_U=1.
    represented = [(big,full_type),(full_type,full_type),(big,big),
                   (big,repeated) if ideal else (repeated,repeated)]
    second = {_moment_key(t,v):f"fixture_second_{i}" for i,(t,v) in enumerate(represented)}
    p,names = Program(),[]
    unit = F(7,13) if ideal else F(3,11)
    tables,budget,stats = _pair_table(p,names,side,pop,second,unit,d,set())
    totals = {h:{k:{} for k in KEYS} for h in range(1,WHITE+1)}
    _histograms(totals,side,pop,tables,budget,unit)
    model = conic.model([*pop.values(),*second.values(),*names],p.blocks,p.equations)
    for current in (forest,(full_type,)):
        count = Counter(current)
        W = prod(t[1]+1 for t in current) if ideal else 1
        if sum(t[1] for t in current)!=d:
            raise ValueError("Wrong fixture rank")
        point = {v:F(W*count[t])/unit for t,v in pop.items()}
        for t,v in represented:
            point[second[_moment_key(t,v)]] = F(W*count[t]*count[v])/(N*unit)
        for t,v in combinations_with_replacement(types,2):
            label = _pair_name(side,t,v)
            if label in names:
                point[label] = F(W*count[t]*(count[v]-int(t==v)))
        for t in types:
            for role in ROLES:
                if not budget[t][role]:
                    continue
                amount = F(0)
                for v in types:
                    c = tables[v]
                    paid = c.regular_count if role=="regular" else c.coarse_count-c.regular_count
                    amount += F(W*count[t]*(count[v]-int(t==v))*paid,c.order if ideal else 1)
                point[_budget_name(side,t,role)] = amount
        conic.check_point(model,point)
        literal = census._direct_fixture(current,ideal)
        for h in totals:
            expected = (literal[0][0][h],literal[2][0][h],literal[1][0][h]-literal[2][0][h])
            got = tuple(WHITE*conic.value(totals[h][k],point) for k in (side,side+"_regular",side+"_loss"))
            if got!=expected:
                raise ValueError("An original multiplicity or marked-wall payment failed literal recomputation")
    if not stats["represented_feasible"] or not stats["latent_unordered_pairs"] or not stats["represented_impossible_fixed_zero"]:
        raise ValueError("The factorial fixture missed a representation case")
    return stats


def local_checks():
    return dict(
        finite=_fixture_side("finite",(("A",53),("A",2),("A",2)),("D",57)),
        ideal=_fixture_side("ideal",(("A",54),("A",1),("A",1)),("A",56)),
        finite_rank=N,cusp_factor_rank=N-1,distinct_occurrences_on_diagonal=True,
        repeated_three_factor_cusp_literal=True,single_full_rank_boundary=True,
        all_55_bins_paid_and_total_compared=True)
