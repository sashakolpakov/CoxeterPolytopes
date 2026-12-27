"""The joint finite/ideal polygon payment cone, including coupon integrality.

Use five finite corner letters: regular F, coarse-only E, remaining acute A,
right R, and coupon-bearing right C. At an ideal corner use regular I,
coarse-only J, or unpaid U. The coarse same-component/distance rule is
binary, includes every regular corner, and pays no finite right corner.
A finite-eight/ideal-five coupon pays one half and is on a finite right
corner. Its local theorem applies through dimension 80, including arbitrary
product cusps. Each actual triangle has at least two regular units; each
actual quadrilateral has a coarse unit and at least one regular-plus-coupon
unit. The angle sum bounds the number of right angles by one and three.

Map each actual face to the word of its cyclically ordered corners. Tabulate
by the parent's number of ideal vertices and number of mixed boundary sides.
Words with identical integral role totals may share a column. Nonnegative
face occupation divided by the number of two-faces recovers the parent's
observations exactly. Conversely, a word mixture is a solution of this role
fiber. Geometry and other constraints can further restrict that necessary
cone. The projection uses no new master variable. A rational phase-I simplex
decides the complete 7-coordinate cone for each of its ten statuses, and a
separate certificate replay checks every supplied face mixture or all words
and the strict observed violation for every separating inequality.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product

from . import conic, polygon_vertex_status as status
from .cusp_height_pricing import _checked_point
from .moments import Program

BANK = "polygon_payment_words"
SOURCES = tuple(sorted(set((*status.SOURCES,
    "research/global_formulation/polygon_vertex_status.py",
    "research/global_formulation/cusp_height_pricing.py",
    "research/global_formulation/polygon_payment_words.py",
    "results/fresh_finite8_ideal5_combined_payments_20261017.md",
    "manuscripts/finite_volume57_consolidated.tex"))))
LETTERS = "FEARCIJU"
IDEAL = set("IJU")
CLASSES = tuple((name,j,m) for name,groups in (("triangle",status.TRIS),("quad",status.QUADS)) for j,m in groups)
# Internal coordinate 4 counts coupon-bearing right corners, twice the
# physical 'coupon' weight in the parent. Every word column is integral.
ROLES = ("right","finite","ideal","coupon","coarse_extra_finite","coarse_extra_ideal")


def _column(word):
    tally = Counter(word)
    right = tally["R"]+tally["C"]
    regular = tally["F"]+tally["I"]
    if len(word)==3:
        if right>1 or regular<2:
            return None
    elif len(word)==4:
        if right>3 or regular+tally["E"]+tally["J"]<1 or 2*regular+tally["C"]<2:
            return None
    else:
        raise ValueError("Expected a triangle or quadrilateral")
    ideal = tuple(letter in IDEAL for letter in word)
    changes = sum(bit!=ideal[i-1] for i,bit in enumerate(ideal))
    key = ("triangle" if len(word)==3 else "quad",sum(ideal),changes)
    return key,(1,right,tally["F"],tally["I"],tally["C"],tally["E"],tally["J"])


@cache
def _catalogue():
    counts = {key:Counter() for key in CLASSES}
    for size in (3,4):
        for word in product(LETTERS,repeat=size):
            item = _column(word)
            if item is not None:
                key,col = item
                counts[key][col] += 1
    if any(not counts[key] for key in CLASSES):
        raise ValueError("A polygon status lost all of its words")
    return {key:tuple(sorted(items)) for key,items in counts.items()},counts


def _coordinates(key):
    name,j,m = key
    length = 3 if name=="triangle" else 4
    def role_slot(role):
        ideal_role = role in ("ideal","coarse_extra_ideal")
        if (not j and ideal_role) or (j==length and not ideal_role):
            return None
        return status._role_name(name,j,m,role)
    return (status._class_name(*key),*(role_slot(role) for role in ROLES))


def _target(key,point):
    return tuple((2 if i==4 else 1)*point[name] if name is not None else F(0)
                 for i,name in enumerate(_coordinates(key)))


def _dot(x,y):
    return sum((a*b for a,b in zip(x,y,strict=True)),F(0))


def _decide(columns,target):
    """Bland's phase-I simplex, minimizing the sum of artificial variables."""
    if min(target)<0:
        raise ValueError("Registered polygon margins must be nonnegative")
    n,m = len(columns),len(target)
    if not any(target):
        return dict(kind="feasible",mixture=[])
    basis = [n+i for i in range(m)]
    values = list(map(F,target))
    tableau = [[F(col[i]) for col in columns]+[F(i==j) for j in range(m)] for i in range(m)]
    while True:
        # The artificial variables have original columns I and cost one.
        artificial = [i for i,b in enumerate(basis) if b>=n]
        cost = sum((values[i] for i in artificial),F(0))
        if not cost:
            mixture = sorted((j,v) for j,v in zip(basis,values,strict=True) if j<n and v>0)
            return dict(kind="feasible",mixture=mixture)
        entering = next((j for j in range(n+m) if j not in basis and
                         sum(tableau[i][j] for i in artificial)>int(j>=n)),None)
        if entering is None:
            separator = [-sum((tableau[i][n+j] for i in artificial),F(0)) for j in range(m)]
            return dict(kind="separated",separator=separator)
        positive = [i for i in range(m) if tableau[i][entering]>0]
        if not positive:
            raise ValueError("The nonnegative phase-I cost cannot be unbounded below")
        leaving = min(positive,key=lambda i:(values[i]/tableau[i][entering],basis[i]))
        pivot = tableau[leaving][entering]
        tableau[leaving] = [v/pivot for v in tableau[leaving]]
        values[leaving] /= pivot
        for i in range(m):
            if i==leaving or not tableau[i][entering]:
                continue
            factor = tableau[i][entering]
            tableau[i] = [v-factor*w for v,w in zip(tableau[i],tableau[leaving],strict=True)]
            values[i] -= factor*values[leaving]
        basis[leaving] = entering


def _replay(columns,target,witness):
    if witness["kind"]=="feasible":
        if set(witness)!={"kind","mixture"}:
            raise ValueError("Unexpected fields in word mixture")
        reconstructed = [F(0)]*len(target)
        indices = set()
        for j,raw in witness["mixture"]:
            if type(j) is not int or not 0<=j<len(columns) or j in indices or F(raw)<=0:
                raise ValueError("Invalid word-column occupation")
            indices.add(j)
            for i,count in enumerate(columns[j]):
                reconstructed[i] += F(raw)*count
        if tuple(reconstructed)!=target:
            raise ValueError("Word mixture failed an original status marginal")
        return None
    if witness["kind"]!="separated" or set(witness)!={"kind","separator"}:
        raise ValueError("Need an exact occupation or a separating row")
    row = tuple(F(v) for v in witness["separator"])
    if len(row)!=len(target) or any(_dot(row,col)<0 for col in columns) or _dot(row,target)>=0:
        raise ValueError("Word separator failed its sign or strict-separation test")
    return row


def _record(parent,point,witnesses):
    if status.BANK not in parent["metadata"]["moment_coordinates"]:
        raise ValueError("Missing parent polygon status registry")
    if (parent["metadata"]["threshold"],parent["metadata"]["upper_dimension"])!=(57,57):
        raise ValueError("Expected a fixed dimension-57 source model")
    catalog,counts = _catalogue()
    rows,records = {},[]
    for key,witness in zip(CLASSES,witnesses,strict=True):
        target = _target(key,point)
        row = _replay(catalog[key],target,witness)
        entry = dict(polygon_class=key,columns=len(catalog[key]),words=sum(counts[key].values()),
                     column_sha256=conic.digest_bytes(conic.canonical(catalog[key])),witness=witness)
        if row is not None:
            physical = {name:(2 if i==4 else 1)*row[i]
                        for i,name in enumerate(_coordinates(key)) if name is not None and row[i]}
            slack = conic.value(physical,point)
            if slack!=_dot(row,target):
                raise ValueError("Word inequality failed in the parent's physical units")
            row_id = BANK+"_"+conic.digest_bytes(conic.canonical(physical))[:16]
            rows[row_id] = physical
            entry.update(row_id=row_id,source_slack=slack)
        records.append(entry)
    details = dict(n=57,source_point_sha256=conic.digest_bytes(conic.canonical(point)),classes=records,
                   added_variables=0,added_scalar_rows=len(rows),scope=__doc__,
                   status="EXACT_POLYGON_WORD_SEPARATION" if rows else "ALL_POLYGON_WORD_FIBERS_FEASIBLE",
                   accepted_bounds_changed=False)
    return rows,details


def extend(parent,point):
    point = _checked_point(parent,point)
    catalogue,_ = _catalogue()
    witnesses = [_decide(catalogue[key],_target(key,point)) for key in CLASSES]
    rows,details = _record(parent,point,witnesses)
    if not rows:
        return parent,details
    p = Program()
    for name,row in rows.items():
        p.ge(name,row)
    key = BANK+"_"+conic.digest_bytes(conic.canonical(list(rows)))[:16]
    if key in parent["metadata"]:
        raise ValueError("An installed word inequality excluded a feasible parent point")
    return conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                       dict(parent["metadata"],**{key:details})),details


def verify_pricing(parent,point,details):
    witnesses = [entry["witness"] for entry in details["classes"]]
    _,expected = _record(parent,point,witnesses)
    if conic.plain(expected)!=conic.plain(details):
        raise ValueError("Polygon word certificate did not replay")
    return dict(exact_word_fiber_or_separator_per_class=True,original_coordinate_rows=True)


def local_checks():
    catalog,counts = _catalogue()
    # Independent logical inequality on either class with two ideal corners.
    target = (F(1),F(4,3),F(0),F(1,3),F(4,3),F(2,3),F(0))
    rule = (-1,0,1,1,0,0,1)
    for key in (("quad",2,2),("quad",2,4)):
        if any(_dot(rule,col)<0 for col in catalog[key]) or _dot(rule,target)!=F(-2,3):
            raise ValueError("Two-finite-slot regression failed")
        if _replay(catalog[key],target,_decide(catalog[key],target)) is None:
            raise ValueError("Expected a strict separation of the local old margins")
    for key,columns in catalog.items():
        sample = tuple((F(a,9)+F(2*b,7)) for a,b in zip(columns[0],columns[-1],strict=True))
        if _replay(columns,sample,_decide(columns,sample)) is not None:
            raise ValueError("Rejected an explicit rational two-word mixture")
    return dict(statuses=len(catalog),distinct_word_columns=sum(map(len,catalog.values())),
                admitted_ordered_words=sum(sum(v.values()) for v in counts.values()),
                old_two_ideal_local_slack=F(-2,3),rational_primal_and_dual_replay=True)
