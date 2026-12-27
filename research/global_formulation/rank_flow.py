"""Exact rank-flow LP. The geometric inputs, scope and gaps are in rank_flow.md."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb
from . import conic, data, extremal_prices as price

DOC = "research/global_formulation/rank_flow.md"
M = 10**9
CAP = Q(3657, 1000)
MODES = ("direction", "joint", "catalogue", "combined")
KINDS = ("connected", "disconnected", "ideal")


def spherical(r):
    yield "A"+str(r)
    if r >= 2:
        yield "B"+str(r)
    if r >= 4:
        yield "D"+str(r)
    if 6 <= r <= 8:
        yield "X8" if r == 8 else "E"+str(r)
    if r in (3, 4):
        yield "H"+str(r)
    if r == 4:
        yield "F4"
    if r == 2:
        yield "I2"


def affine(r):
    yield "A"+str(r), Q(r*(r+2), 6*(r+1)), Q((r+2)//2, r+1)
    if r >= 2:
        yield "C"+str(r), Q(r, 4), Q(int(r == 2), 2)
    if r >= 3:
        yield "B"+str(r), Q(r*r, 8*(r-1)), {3: Q(9, 16), 4: Q(2, 3)}.get(r, Q(r, 4*(r-1)))
    if r >= 4:
        yield "D"+str(r), Q(r+2, 8), Q(3, 4) if r == 4 else Q(1, 2)
    if r in (2, 4, 6, 7):
        yield {2:"G2", 4:"F4", 6:"E6", 7:"E7"}[r], {2:Q(1,3), 4:Q(1,2), 6:Q(8,9), 7:Q(3,4)}[r], Q(int(r <= 4), 2)
    # E8 is grouped separately on the first arc.


@cache
def directional(t):
    return tuple(Q(x, M) for x in price.directions(t))


def cheapest(r, rates, exceptional, slot):
    choices = []
    for t in spherical(r):
        floor = Q(rates[t][int(not exceptional)], M)
        base = joint = Q(0)
        if not exceptional:
            a = directional(t)
            base, joint = a[0], a[slot]
        choices.append(((base, joint, max(base, floor), max(joint, floor)), t))
    return tuple(min((cost[i], t) for cost, t in choices) for i in range(4))


class Network:
    def __init__(self):
        self.arcs = []
        self.out = defaultdict(list)
        self.incoming = defaultdict(list)

    def add(self, u, v, rows):
        assert u != v and len(rows) == 4
        key = "arc"+str(len(self.arcs))
        self.arcs.append((key, u, v, rows))
        self.out[u].append(key)
        self.incoming[v].append(key)
        return key

    def constant(self, u, v, gain, note):
        return self.add(u, v, ((Q(gain), note),)*4)

    def price(self, u, v, choices):
        return self.add(u, v, tuple((-c, t) for c,t in choices))


def network(n, rates):
    assert n in range(22, 26)
    g = Network()
    roots = {k:g.constant("start", k, 0, k) for k in KINDS}
    # A connected component at a finite maximum. No catalogue for this case.
    base = Q(1, 201)**2
    stronger = (price.radical(5)[0]-2)**2
    for t in ("A"+str(n), "B"+str(n), "D"+str(n)):
        f = price.factor_lower(t)
        g.add("connected", "end", tuple((1-Q(int(f*c*M), M), t)
                                        for c in (base, stronger, base, stronger)))

    # A suffix has exactly 'left' rank still to insert. Mask bits 1,2
    # permit one J and one alpha floor respectively. Plain has no exception.
    @cache
    def suffix(left, mask, plain=False):
        if not left:
            return "end"
        node = f'F{left}_{mask}_{int(plain)}'
        options = [(mask, 1 if plain else 2)]
        if mask & 1:
            options.append((mask-1, 0))
        if mask & 2:
            options.append((mask-2, 1))
        for r in range(1, left+1):
            for next_mask, slot in options:
                g.price(node, suffix(left-r, next_mask, plain), cheapest(r, rates, False, slot))
        return node

    g.constant("disconnected", "finite", 1, "energy budget")
    for r in range(1, n):
        # Move the exception first if present. If none, any first component.
        g.price("finite", suffix(n-r, 3 if r == 1 else 0), cheapest(r, rates, True, 0))
        for slot in (0, 1):
            g.price("finite", suffix(n-r, slot, True), cheapest(r, rates, False, slot))
    for copies in range(1, (n-1)//8+1):
        # Distinguished A1 and every special E8, all paid as one group.
        basic = Q(copies)*directional("X8")[0]
        joint = Q(9*copies, 29) if copies >= 2 else basic
        imported = (Q(172721240, M) if copies == 1 else Q(281250000*copies, M))
        costs = basic, joint, max(basic, imported), max(joint, imported)
        g.price("finite", suffix(n-1-8*copies, 3),
                tuple((c, f'A1+{copies}*special_E8') for c in costs))

    @cache
    def link(left, slope):
        if not left:
            return "end"
        node = f'I{left}_{int(slope != 0)}'
        for r in range(1, left+1):
            choices = list(affine(r))
            raw = min((v, t) for t,v,p in choices)
            covered = min((v+slope*p, t) for t,v,p in choices)
            g.price(node, link(left-r, slope), (raw, covered, raw, covered))
        return node

    for copies in range((n-1)//8+1):
        for slope in (Q(0), CAP-3):
            raw = CAP-Q(copies, 2)
            # For >=2 E8 use the two-copy inequality. Its continuation
            # charges only variance, so always use the zero-slope suffix.
            if copies >= 2:
                if slope:
                    continue
                tight = Q(7,4)-Q(copies,2) if copies == 2 else Q(0)
            else:
                tight = 3+slope-(1+slope)*Q(copies, 2)
            g.add("ideal", link(n-1-8*copies, slope),
                  tuple((x, f'{copies}*affine_E8 slope {slope}') for x in (raw, tight, raw, tight)))
    return g, roots


def build(n, rates):
    graph, roots = network(n, rates)
    blocks, eq, labels, variables, registry = [], [], [], [], defaultdict(list)
    def ge(label, row):
        blocks.append(dict(name=label, entries=[[row]]))
    def equality(label, row):
        eq.append(row)
        labels.append(label)
    def var(name, measure, nonnegative=True):
        variables.append(name)
        registry[measure].append([[name], name])
        if nonnegative:
            ge("positive_"+name, {name:Q(1)})
        return {name:Q(1)}
    def total(rows):
        return conic.plus(*rows)
    add, mul = conic.plus, conic.times
    for key, u, v, row in graph.arcs:
        var(key, "marked_paths")
    for node in sorted(graph.out):
        equality("flow_"+node, add(conic.form(int(node=="start")),
                 {a:Q(1) for a in graph.incoming[node]}, {a:Q(-1) for a in graph.out[node]}))

    # One common set of face, edge and sector counts. Units are unscaled counts.
    V, H, edges, faces, cells, tri, quad, large, over, bad, weight = [
        var(k, "incidences") for k in ("finite_vertices", "ideal_ends", "edges",
            "faces", "cells", "tri", "quad", "large", "over", "bad", "weight")]
    ge("marked_finite", add(V,{roots["connected"]:-1,roots["disconnected"]:-1}))
    ge("marked_ideal", add(H, {roots["ideal"]:-n}))
    equality("edge_ends", add(mul(2,edges),mul(-n,V),mul(-1,H)))
    equality("face_sizes",add(faces,mul(-1,add(tri,quad,large))))
    sides = add(mul(3,tri),mul(4,quad),mul(5,large),over)
    equality("polygon_edge_flags",add(sides,mul(1-n,edges)))
    atoms = data.atoms()
    banks = {group:[var(f'{group}_{i}',group) for i in range(26)]
             for group in ("finite","ideal","triangle","quadrilateral","other")}
    totals = dict(finite=mul(comb(n,2),V), ideal=mul(Q(n-1,2),H),
                  triangle=mul(3,tri),quadrilateral=mul(4,quad),other=add(mul(5,large),over))
    for group, bank in banks.items():
        equality("corner_count_"+group, add(total(bank),mul(-1,totals[group])))
    for j in range(26):
        equality(f"feature_marginal_phi{j}_potential0",total(
            mul(coef*atoms[i][j],bank[i]) for group,bank in banks.items()
            for coef in [1 if group in ("finite","ideal") else -1]
            for i in range(26) if atoms[i][j]))

    # The four objective columns evaluate exactly the same flows.
    for index, mode in enumerate(MODES):
        var("gap_"+mode, "comparisons", False)
        ge("cap_"+mode, {"":CAP, "gap_"+mode:-1})
    def snapshot():
        metadata = dict(threshold=n, upper_dimension=n, parity="odd" if n%2 else "even",
            equality_labels=list(labels), intrinsic_feature_coordinates=26,
            selected_vertex_or_face_diagram_lists_used=False,
            all_measures_are_necessary_moments_not_realizability_assertions=True,
            actual_polytope_lift=DOC, spherical_and_affine_rank_parameters_unbounded=True,
            moment_coordinates=dict(registry), measure_mass_scales={s:1 for s in registry},
            independent_source_review_complete=False, scope="conditional terminal dimension, unit mass",
            modes=list(MODES), root_arcs=roots)
        return conic.model(variables, list(blocks), list(eq), metadata)

    def bound(index):
        ge("budget_"+MODES[index], add({"gap_"+MODES[index]:-1},
           {key:row[index][0] for key,u,v,row in graph.arcs if row[index][0]}))
    bound(0)
    base_model = snapshot()
    for i in range(1, 4):
        bound(i)
    # Section 3 and Part I, final coupled estimates in count units.
    pairs = mul(n-2,faces)
    lines = mul(comb(n-1,2),edges)
    lam = Q(2,n-2)*(Q(73,12)-Q(23,4*(n-1)))
    eps = Q(2*(5*n-1),(n-1)*(n-4)*(9*n-1))
    kap = Q(5*(n-1)**2*(n-2),4*n*(n-4)*(9*n-1))
    U = 6+Q(12,n-4+n%2)
    ge("bad_capacity",add(cells,mul(-1,bad)))
    ge("cell_lower",add(weight,pairs,bad,mul(-7,cells)))
    ge("edge_upper",add(mul(lam,lines),mul(-9*lam,bad),mul(-1,weight)))
    ge("three_face_Euler",add(mul(3,pairs),mul(-6,cells),mul(-3,bad),mul(-1,lines)))
    ge("cusp_average",add(mul(U,cells),mul(-kap,bad),mul(eps,lines),mul(-1,pairs)))
    ge("polygon_average",add(mul(4+Q(4,n-2+n%2),faces),mul(-1,sides)))
    return graph, roots, base_model, snapshot()
