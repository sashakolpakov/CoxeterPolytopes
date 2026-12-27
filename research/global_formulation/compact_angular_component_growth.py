"""Meeting-set growth with one fixed mark surviving at both ranks."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
import json

from . import compact_angular_face_series as series
from . import compact_angular_pooled_growth as geometry
from .compact_angular_face_series import am, curv, join, column, weight

ROOT = Path(__file__).resolve().parents[2]
DESCRIPTION = "research/global_formulation/compact_angular_component_growth.md"
SAMPLES = {9: "results/compact_distance_20261223/n9/gale2lp/edgecount1/",
           10: "results/compact_distance_20261223/n10/ball1lp/diamprice1/"}
SUPPLEMENTS = tuple(sorted({
    series.DESCRIPTION, *series.SUPPLEMENTS, geometry.DESCRIPTION, *geometry.SUPPLEMENTS,
    "research/global_formulation/compact_angular_face_series.py",
    "research/global_formulation/compact_angular_pooled_growth.py",
    "research/global_formulation/compact_angular_model.py",
    *[root + name + ".json" for root in SAMPLES.values() for name in ("points","result")],
}))


@lru_cache(None)
def price(d, j):
    assert 1 <= j < d
    candidates = []
    for k in range(j):
        a, b = d-k, j-k
        if a == 2:
            local = Q(1)
        elif (a,b) == (3,1):
            local = Q(3)
        else:
            D = 5 if a == 3 else geometry.degree(a)
            local = Q(D-b+1, b)
        candidates.append(local * Q(comb(j,k), comb(j+1,k)))
    assert min(candidates) > 0
    return min(candidates)


def marks(n):
    """The full schema of represented single, double and higher marks."""
    yield from series.indices(n-2)
    yield (curv.A1,)
    for T in sorted(curv.schema(n-3)):
        if T[1] <= n-3:
            yield curv.A1,T


def comparisons(n):
    for mu in marks(n):
        t = weight(mu)
        for r in range(t+1,n):
            c = price(n-t,r-t)
            yield r,mu,c


def rows(n):
    assert n in (8,9,10)
    for r,mu,c in comparisons(n):
        yield "ge",join("component_growth",r,*mu),{
            column(r,mu): c.numerator, column(r+1,mu): -c.denominator}


def control(fixture):
    from . import solver_gate as gate
    _,_,_,_,G,vertices,*_ = fixture.example()
    allowed = sorted({T for types in am.scope(8,False).values() for T in types})
    faces = {tuple(sorted(I)) for v in vertices for I in geometry.subsets(v)}
    diagrams = {I: tuple(sorted(T for T,_ in am.match_components(I,G,allowed))) for I in faces}
    # Two independent ways of counting marks. Count components in each
    # diagram, then recover every column by fixing the physical walls first.
    data, physical = Counter(), Counter()
    for I,types in diagrams.items():
        n = len(I)
        for mu in series.subset_counts(series.monomial(types)):
            data[column(n,mu)] += 1/series.scale(mu)
        k = types.count(curv.A1)
        data[column(n,(curv.A1,))] += k
        for T,freq in Counter(types).items():
            data[column(n,(curv.A1,T))] += k*(freq-int(T==curv.A1))
        for size in range(n+1):
            for B in combinations(I,size):
                if any(G[i][j] != 0 for i in B for j in I if j not in B):
                    continue
                mu = diagrams[B]
                if len(mu) > 2 and curv.A1 in mu:
                    continue
                physical[column(n,mu)] += 2 if len(mu)==2 and mu[0]==mu[1] else 1
    assert physical == data
    support = 0
    for _,tag,row in rows(8):
        assert len(row)==2 and sum(data[v]*c for v,c in row.items()) >= 0, tag
        support += int(all(data[v] for v in row))
    assert support > 0
    violations = {}
    for n,folder in SAMPLES.items():
        path = ROOT/folder
        record = json.loads((path/"result.json").read_bytes())
        assert gate.file_digest(path/"points.json")==record["files"]["points.json"]
        points = json.loads((path/"points.json").read_bytes())
        arrays = list(rows(n))
        assert len(set(tag for _,tag,_ in arrays))==len(arrays)
        for name,point in points.items():
            x = {key:Q(v) for key,v in point.items()}
            values = {tag:sum(c*x.get(key,0) for key,c in row.items()) for _,tag,row in arrays}
            bad = {tag:value for tag,value in values.items() if value < 0}
            violations[f"{n}_{name}"] = bad
            if n == 9 and name in ("positive","combined","ray"):
                assert not x.get("face_single_3_B2") and x["face_single_4_B2"]>0
                assert bad["component_growth_3_B2"] < 0
            if n == 10 and name == "face_single_9_D9":
                assert not x.get("face_single_4_A2") and x["face_single_5_A2"]>0
                assert bad["component_growth_4_A2"] < 0
    assert {"9_positive","9_ray","9_combined","10_face_single_9_D9"} <= violations.keys()
    return dict(rows=len(list(rows(8))),variables=0,faces=len(faces),
                physical_mark_checks=len(physical),positive_tests=support,
                prices={f"{d}_{j}":price(d,j) for d in range(2,11) for j in range(1,d)},
                projected_violations=violations)
