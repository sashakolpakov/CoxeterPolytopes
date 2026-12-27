"""Exact projected rows from certified upper bounds on omitted flow occupations.

For R = k + sum a_j y_j >= 0 and upper bounds H_j >= y_j on nonnegative
omitted occupations, k + sum_{a_j>0} a_j H_j >= 0. Dividing that retained
form by -a_i gives an upper bound on y_i for a_i<0. A few rounds propagate
native supply bounds along shared flow equations. Each selected expression is
expanded into original inequalities and signed equalities for exact checking.
"""
from fractions import Fraction as F
from heapq import heappop, heappush
from typing import NamedTuple
from . import conic

ZERO,ONE = F(0),F(1)


class Row(NamedTuple):
    kind: str
    index: int
    sign: int
    retained_value: F
    positive: tuple
    negative: tuple


class Recipe(NamedTuple):
    row_index: int
    parents: tuple


class Bound(NamedTuple):
    recipe: Recipe
    target: str
    divisor: F
    value: F


def _original(model,p,i):
    return model["equations"][i] if p=="e" else model["blocks"][i]["entries"][0][0]


def _rows(model,absent,point):
    rows = []
    for p,n in (("g",len(model["blocks"])),("e",len(model["equations"]))):
        for i in range(n):
            r = _original(model,p,i)
            missing = [(v,c) for v,c in r.items() if v in absent and c]
            if not missing or (p=="g" and len(r)==1 and missing[0][1]>0):
                continue
            retained = [(v,c) for v,c in r.items() if v and v not in absent and c]
            if any(v not in point for v,_ in retained):
                continue
            price = r.get("",ZERO)+sum((c*point[v] for v,c in retained if point[v]),ZERO)
            for s in ((1,-1) if p=="e" else (1,)):
                pos = tuple((v,s*c) for v,c in missing if s*c>0)
                neg = tuple((v,-s*c) for v,c in missing if s*c<0)
                rows.append(Row(p,i,s,s*price,pos,neg))
    return rows


def _quote(row,best,nodes):
    price, parents = row.retained_value,[]
    for v,a in row.positive:
        n = best.get(v)
        if n is None:
            return None
        parents.append(n)
        if nodes[n].value:
            price += a*nodes[n].value
    return price,tuple(parents)


def _propose(rows,depth,fanout):
    nodes,best = [],{}
    for _ in range(depth):
        updates = {}
        for i,row in enumerate(rows):
            if not row.negative or len(row.positive)+len(row.negative)>fanout:
                continue
            quote = _quote(row,best,nodes)
            if quote is None:
                continue
            price,parents = quote
            recipe = Recipe(i,parents)
            for v,a in row.negative:
                value = price/a
                if v in best and nodes[best[v]].value<=value:
                    continue
                if v not in updates or value<updates[v].value:
                    updates[v] = Bound(recipe,v,a,value)
        if not updates:
            break
        for v,entry in updates.items():
            best[v] = len(nodes)
            nodes.append(entry)
    candidates = []
    for i,row in enumerate(rows):
        if row.positive:
            quote = _quote(row,best,nodes)
            if quote is not None and quote[0]<0:
                candidates.append((quote[0],Recipe(i,quote[1])))
    candidates.sort(key=lambda item:(item[0],item[1].row_index))
    return nodes,best,candidates


def _bump(total,k,value):
    if value:
        total[k] = total.get(k,ZERO)+value
        if not total[k]:
            del total[k]


class BudgetReached(Exception):
    pass


def _expand(recipe,rows,nodes,atoms,budget):
    # All upper bounds depend on older nodes only. Sum every incoming
    # nonnegative demand before expanding each node once.
    weights,demands,todo = {},{},[]
    work = 0
    def apply(current,multiplier,except_target=None):
        nonlocal work
        row = rows[current.row_index]
        work += 1+len(row.negative)+len(row.positive)
        if work>budget:
            raise BudgetReached
        _bump(weights,(row.kind,row.index),row.sign*multiplier)
        for (v,a),n in zip(row.positive,current.parents,strict=True):
            if nodes[n].target!=v:
                raise ValueError("Wrong occupied coordinate in the bound proof")
            if n not in demands:
                heappush(todo,-n)
            _bump(demands,n,multiplier*a)
        for v,a in row.negative:
            if v!=except_target:
                i,u = atoms[v]
                _bump(weights,("g",i),multiplier*a/u)
    apply(recipe,ONE)
    while todo:
        i = -heappop(todo)
        node = nodes[i]
        apply(node.recipe,demands.pop(i)/node.divisor,node.target)
    return weights,work


def refine(model,outer,origins,atoms,groups,certs,point,*,limit=64,depth=2,fanout=96,
           proof_budget=20000,work_budget=1500000):
    if not (1<=limit<=512 and 1<=depth<=4 and 2<=fanout<=1024):
        raise ValueError("Use at most 512 cuts, four bound rounds and 1024 terms per propagated row")
    rows = _rows(model,atoms,point)
    nodes,best,priced = _propose(rows,depth,fanout)
    selected,seen,work,skips = [],set(),0,0
    for raw,recipe in priced:
        if len(selected)>=limit or work>=work_budget:
            break
        remaining = min(proof_budget,work_budget-work)
        try:
            weights,spent = _expand(recipe,rows,nodes,atoms,remaining)
        except BudgetReached:
            work += remaining
            skips += 1
            continue
        work += spent
        flat = {}
        for (p,i),a in weights.items():
            if p=="g" and a<0:
                raise ValueError("Negative scalar in an upper-flow proof")
            for v,c in _original(model,p,i).items():
                _bump(flat,v,a*c)
        if any(v in atoms for v in flat) or not flat or conic.value(flat,point)!=raw or raw>=0:
            raise ValueError("The exact original-row sum disagrees with the projected violation")
        ordered = sorted(flat.items())
        key = tuple((v,c/abs(ordered[0][1])) for v,c in ordered)
        if key in seen:
            continue
        seen.add(key)
        group = [(p,i,a) for (p,i),a in weights.items()]
        origins["g"].append(("a",len(groups),ONE))
        groups.append(group)
        selected.append(dict(name=f"flow_upper_projection_{len(selected)}",entries=[[flat]]))
        for cert in certs:
            cert["scalar_multipliers"].append(ZERO)
    augmented = conic.model(outer["variables"],[*outer["blocks"],*selected],outer["equations"],outer["metadata"])
    return augmented,dict(quoted_orientations=len(rows),bounded_occupations=len(best),
        generated_bound_nodes=len(nodes),strictly_violated_candidates=len(priced),selected=len(selected),
        expansion_work=work,resource_skips=skips,limit=limit,depth=depth,fanout=fanout,
        strongest_screened_raw_slack=priced[0][0] if priced else None)


def fixture():
    # y-u>=0, u-v=0, x+v-w-1>=0 and 5w>=0 imply x+y-1>=0.
    rows = [conic.form(y=1,u=-1),conic.form(-1,x=1,v=1,w=-1),conic.form(u=2),
            conic.form(v=3),conic.form(w=5)]
    model = conic.model(["x","y","u","v","w"],[dict(name=str(i),entries=[[r]]) for i,r in enumerate(rows)],
                        [conic.form(u=1,v=-1)])
    outer = conic.model(["x","y"],[],[])
    origins,groups = {"g":[],"e":[]},[]
    atoms = {v:(i,F(k)) for v,i,k in (("u",2,2),("v",3,3),("w",4,5))}
    child,report = refine(model,outer,origins,atoms,groups,[],{"x":ZERO,"y":ZERO})
    expected = conic.form(-1,x=1,y=1)
    i = next(i for i,b in enumerate(child["blocks"]) if b["entries"][0][0]==expected)
    weights = {(p,j):a for p,j,a in groups[origins["g"][i][1]]}
    if weights!={("g",0):ONE,("e",0):ONE,("g",1):ONE,("g",4):F(1,5)}:
        raise ValueError("The two-stage upper projection fixture failed its exact proof")
    return dict(two_stage_upper=True,nonunit_singleton=True,selected=report["selected"])
